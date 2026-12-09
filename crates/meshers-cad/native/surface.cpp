// Copyright (c) 2026 Kevin Marchais
#include "cad.hpp"

#include <BRepMesh_IncrementalMesh.hxx>
#include <BRep_Tool.hxx>
#include <Poly_PolygonOnTriangulation.hxx>
#include <Poly_Triangulation.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>

#include <chrono>
#include <cstdint>
#include <map>
#include <utility>

namespace meshers_cad {
namespace {
constexpr double ANGULAR_DEFLECTION = 0.5; // radians, the OCCT default: the chord decides

struct Welder {
    std::vector<std::array<double, 3>> points;
    std::map<int, std::size_t> vertices;                      // TopoDS_Vertex index -> point
    std::map<std::pair<int, int>, std::size_t> edge_nodes;    // (edge index, node) -> point
    std::map<int, int> edge_node_counts;

    std::size_t add(const gp_Pnt& p) {
        points.push_back(xyz(p));
        return points.size() - 1;
    }
    template<class Key>
    std::size_t shared(std::map<Key, std::size_t>& map, const Key& key, const gp_Pnt& p) {
        const auto [it, inserted] = map.try_emplace(key, 0);
        if (inserted) it->second = add(p);
        return it->second;
    }
};
} // namespace

// The tessellation of every face, welded where faces share an edge: the nodes of
// an edge are the same in each face that bounds it, so they are matched through
// the edge's polygon on each triangulation rather than by position. Each triangle
// keeps the one-based file index of its face, oriented outward.
void surface(std::ostream& out, const Solid& solid, const Options& o) {
    if (!(o.chord_tolerance > 0) || !std::isfinite(o.chord_tolerance))
        throw std::runtime_error("The surface route needs a positive chord tolerance");
    const auto start = std::chrono::steady_clock::now();
    const BRepMesh_IncrementalMesh mesher(solid.shape, o.chord_tolerance, Standard_False,
                                          ANGULAR_DEFLECTION, Standard_True);
    if (!mesher.IsDone()) throw std::runtime_error("OpenCASCADE could not tessellate the solid");

    ShapeMap edges, vertices;
    TopExp::MapShapes(solid.shape, TopAbs_EDGE, edges);
    TopExp::MapShapes(solid.shape, TopAbs_VERTEX, vertices);
    Welder weld;
    std::vector<std::array<std::size_t, 3>> triangles;
    std::vector<std::uint32_t> tags;
    for (std::size_t f = 0; f < solid.faces.size(); ++f) {
        const TopoDS_Face& face = solid.faces[f];
        TopLoc_Location location;
        const Handle(Poly_Triangulation) mesh = BRep_Tool::Triangulation(face, location);
        if (mesh.IsNull() || mesh->NbTriangles() == 0)
            throw std::runtime_error("OpenCASCADE could not tessellate CAD face " + std::to_string(f + 1));
        const gp_Trsf transform = location.Transformation();
        const auto node = [&](int n) { return mesh->Node(n).Transformed(transform); };
        std::vector<std::size_t> global(static_cast<std::size_t>(mesh->NbNodes()) + 1, SIZE_MAX);

        for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next()) {
            const TopoDS_Edge& edge = TopoDS::Edge(it.Current());
            const Handle(Poly_PolygonOnTriangulation)& polygon =
                BRep_Tool::PolygonOnTriangulation(edge, mesh, location);
            if (polygon.IsNull())
                throw std::runtime_error("CAD face " + std::to_string(f + 1) + " has an edge without a polygon");
            const int count = polygon->NbNodes();
            const int e = edges.FindIndex(edge);
            if (count < 2 || !e) throw std::runtime_error("Invalid CAD edge discretization");
            if (const auto [known, inserted] = weld.edge_node_counts.try_emplace(e, count);
                !inserted && known->second != count)
                throw std::runtime_error("The faces of a CAD edge disagree on its discretization");
            // Order the nodes from the first vertex of the forward edge to its last,
            // the same in every face: by position for an open edge, by parameter
            // for a closed one.
            TopoDS_Vertex first, last;
            TopExp::Vertices(TopoDS::Edge(edge.Oriented(TopAbs_FORWARD)), first, last);
            const bool degenerate = BRep_Tool::Degenerated(edge);
            const bool closed = first.IsSame(last);
            const gp_Pnt start_node = node(polygon->Node(1));
            const bool reverse =
                closed ? polygon->HasParameters() && polygon->Parameter(1) > polygon->Parameter(count)
                       : start_node.Distance(BRep_Tool::Pnt(last)) < start_node.Distance(BRep_Tool::Pnt(first));
            for (int k = 1; k <= count; ++k) {
                const int local = polygon->Node(reverse ? count + 1 - k : k);
                const gp_Pnt p = node(local);
                std::size_t id;
                if (degenerate || k == 1 || k == count) {
                    const TopoDS_Vertex& v = degenerate || k == 1 ? first : last;
                    id = weld.shared(weld.vertices, vertices.FindIndex(v), BRep_Tool::Pnt(v));
                } else {
                    id = weld.shared(weld.edge_nodes, std::pair{e, k}, p);
                }
                global[static_cast<std::size_t>(local)] = id;
            }
        }
        for (int n = 1; n <= mesh->NbNodes(); ++n)
            if (global[static_cast<std::size_t>(n)] == SIZE_MAX)
                global[static_cast<std::size_t>(n)] = weld.add(node(n));

        const bool reversed = face.Orientation() == TopAbs_REVERSED;
        for (int t = 1; t <= mesh->NbTriangles(); ++t) {
            int a, b, c;
            mesh->Triangle(t).Get(a, b, c);
            if (reversed) std::swap(b, c);
            const std::array<std::size_t, 3> tri{global[static_cast<std::size_t>(a)],
                                                 global[static_cast<std::size_t>(b)],
                                                 global[static_cast<std::size_t>(c)]};
            // A triangle on a collapsed edge (a cone apex, a sphere pole) has two
            // corners on one vertex.
            if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2]) continue;
            triangles.push_back(tri);
            tags.push_back(static_cast<std::uint32_t>(f + 1));
        }
    }
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    out << "{\"points\":";
    json(out, weld.points);
    out << ",\"triangles\":";
    json(out, triangles);
    out << ",\"tags\":";
    json(out, tags);
    out << ",\"faces\":" << solid.faces.size() << ",\"deflection_mm\":" << o.chord_tolerance
        << ",\"angular_deflection_rad\":" << ANGULAR_DEFLECTION
        << ",\"tessellation_seconds\":" << seconds << '}';
}
} // namespace meshers_cad

// Copyright (c) 2026 Kevin Marchais
#include "cad.hpp"
#include "prism_sampling.hpp"

#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <IntCurvesFace_ShapeIntersector.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>

#include <optional>
#include <variant>

namespace meshers_cad {
namespace {
using namespace prism_detail;
using Support = std::variant<gp_Pln, gp_Cylinder>;
using EdgeIds = std::set<int>;

Support support(const TopoDS_Face& face) {
    BRepAdaptor_Surface surface(face);
    if (surface.GetType() == GeomAbs_Plane) return surface.Plane();
    if (surface.GetType() == GeomAbs_Cylinder) return surface.Cylinder();
    // IGES may encode the same support as a surface of revolution or extrusion.
    ShapeAnalysis_CanonicalRecognition recognize(face);
    gp_Pln plane;
    gp_Cylinder cylinder;
    if (recognize.IsPlane(LINEAR_MM, plane)) return plane;
    if (recognize.IsCylinder(LINEAR_MM, cylinder)) return cylinder;
    throw std::runtime_error("A prism requires planar caps and planar or cylindrical walls");
}

bool same_wall(const Support& a, const Support& b) {
    if (a.index() != b.index()) return false;
    if (const auto* p = std::get_if<gp_Pln>(&a))
        return p->Axis().Direction().IsParallel(std::get<gp_Pln>(b).Axis().Direction(), angular_tolerance);
    const auto& c = std::get<gp_Cylinder>(a);
    const auto& d = std::get<gp_Cylinder>(b);
    return std::abs(c.Radius() - d.Radius()) <= LINEAR_MM && gp_Lin(c.Axis()).Distance(d.Location()) <= LINEAR_MM;
}

bool translated_edge(const TopoDS_Edge& base, const TopoDS_Edge& lid, const gp_Vec& sweep) {
    BRepAdaptor_Curve curve(base);
    // Endpoints alone cannot distinguish complementary arcs on the same support.
    for (double fraction : {0.0, 0.5, 1.0}) {
        double t = curve.FirstParameter() + fraction * (curve.LastParameter() - curve.FirstParameter());
        gp_Pnt p = curve.Value(t).Translated(sweep);
        BRepExtrema_DistShapeShape distance(BRepBuilderAPI_MakeVertex(p).Vertex(), lid);
        if (!distance.IsDone() || distance.Value() > LINEAR_MM) return false;
    }
    return true;
}

gp_Vec span(const BRepAdaptor_Curve& c) {
    return gp_Vec(c.Value(c.FirstParameter()), c.Value(c.LastParameter()));
}

bool parallel_rail(const TopoDS_Edge& edge, const gp_Vec& sweep) {
    BRepAdaptor_Curve c(edge);
    gp_Lin line;
    if (c.GetType() != GeomAbs_Line && !ShapeAnalysis_CanonicalRecognition(edge).IsLine(LINEAR_MM, line))
        return false;
    gp_Vec d = span(c);
    return std::min((d - sweep).Magnitude(), (d + sweep).Magnitude()) <= LINEAR_MM;
}

struct Topology {
    ShapeMap edges;
    std::vector<EdgeIds> face_edges;
    std::vector<Support> supports;
    explicit Topology(const Solid& solid) {
        for (const auto& face : solid.faces) {
            supports.push_back(support(face));
            ShapeMap local;
            TopExp::MapShapes(face, TopAbs_EDGE, local);
            auto& ids = face_edges.emplace_back();
            for (int j = 1; j <= local.Extent(); ++j) ids.insert(edges.Add(local(j)));
        }
    }

    const TopoDS_Edge& edge(int id) const { return TopoDS::Edge(edges.FindKey(id)); }
};

std::optional<std::vector<Wall>> match_walls(const Topology& topo, int base, int lid,
                                              const gp_Vec& sweep, bool slanted) {
    const auto& bottom = topo.face_edges[base];
    const auto& top = topo.face_edges[lid];
    std::vector<Wall> walls;
    EdgeIds covered;
    std::map<int, int> rails;
    for (int i = 0; i < static_cast<int>(topo.supports.size()); ++i) {
        if (i == base || i == lid) continue;
        const auto& s = topo.supports[i];
        double radius = 0;
        if (const auto* plane = std::get_if<gp_Pln>(&s)) {
            gp_Dir axis = plane->Axis().Direction();
            if (slanted ? std::abs(gp_Vec(axis).Dot(sweep)) > LINEAR_MM
                        : !axis.IsNormal(gp_Dir(sweep), angular_tolerance)) return std::nullopt;
        } else {
            const auto& cylinder = std::get<gp_Cylinder>(s);
            if (!cylinder.Axis().Direction().IsParallel(gp_Dir(sweep), angular_tolerance)) return std::nullopt;
            radius = cylinder.Radius();
        }
        int low = 0, high = 0, sides = 0;
        for (int id : topo.face_edges[i]) {
            if (bottom.count(id)) {
                if (low) return std::nullopt;
                low = id;
            } else if (top.count(id)) {
                if (high) return std::nullopt;
                high = id;
            } else {
                ++sides;
                auto it = rails.find(id);
                if (it != rails.end()) {
                    if (same_wall(s, topo.supports[it->second])) return std::nullopt;
                } else if (!parallel_rail(topo.edge(id), sweep)) return std::nullopt;
                rails[id] = i;
            }
        }
        if (!low || !high || sides < 1 || sides > 2 || !translated_edge(topo.edge(low), topo.edge(high), sweep))
            return std::nullopt;
        covered.insert(low);
        covered.insert(high);
        walls.push_back({topo.edge(low), radius, i + 1});
    }
    if (covered.size() != bottom.size() + top.size()) return std::nullopt;
    return walls;
}

struct Section {
    gp_Ax2 frame;
    gp_Vec sweep;
    std::array<int, 2> caps;
    std::vector<Wall> walls;
};

gp_Pnt first_vertex(const TopoDS_Face& face) {
    ShapeMap vertices;
    TopExp::MapShapes(face, TopAbs_VERTEX, vertices);
    if (vertices.IsEmpty()) throw std::runtime_error("Prism cap has no vertices");
    return BRep_Tool::Pnt(TopoDS::Vertex(vertices.FindKey(1)));
}

Section find_section(const Solid& solid, const Topology& topo) {
    std::vector<int> candidates;
    bool all_planar = true;
    for (int i = 0; i < static_cast<int>(solid.faces.size()); ++i) {
        if (!std::holds_alternative<gp_Pln>(topo.supports[i])) all_planar = false;
        else if (topo.face_edges[i].size() + 2 == solid.faces.size()) candidates.push_back(i);
    }
    // Preserve the original frame for solids admitting more than one cap pair.
    for (bool slanted : {false, true}) {
        if (slanted && !all_planar) break;
        for (auto i = candidates.begin(); i != candidates.end(); ++i) {
            for (auto j = i + 1; j != candidates.end(); ++j) {
                int base = *i, lid = *j;
                const auto& plane = std::get<gp_Pln>(topo.supports[base]);
                gp_Dir normal = plane.Axis().Direction();
                if (!normal.IsParallel(std::get<gp_Pln>(topo.supports[lid]).Axis().Direction(), angular_tolerance)) continue;
                const auto& bottom = topo.face_edges[base];
                const auto& top = topo.face_edges[lid];
                if (std::any_of(bottom.begin(), bottom.end(), [&](int id) { return top.count(id); })) continue;
                gp_Pnt origin = first_vertex(solid.faces[base]);
                double height = gp_Vec(origin, first_vertex(solid.faces[lid])).Dot(normal);
                if (std::abs(height) <= LINEAR_MM) continue;
                gp_Vec perpendicular = gp_Vec(normal) * height, sweep = perpendicular;
                if (slanted) {
                    int rail = 1;
                    while (rail <= topo.edges.Extent() && (bottom.count(rail) || top.count(rail))) ++rail;
                    if (rail > topo.edges.Extent()) continue;
                    sweep = span(BRepAdaptor_Curve(topo.edge(rail)));
                    gp_Vec axis = gp_Dir(perpendicular);
                    if (sweep.Dot(axis) < 0) sweep.Reverse();
                    if (std::abs((sweep - perpendicular).Dot(axis)) > LINEAR_MM) continue;
                }
                if (auto walls = match_walls(topo, base, lid, sweep, slanted)) {
                    gp_Ax2 frame(origin, gp_Dir(perpendicular), plane.Position().XDirection());
                    return {frame, sweep, {base + 1, lid + 1}, std::move(*walls)};
                }
            }
        }
    }
    throw std::runtime_error("Expected a prism with matching caps and one full-height wall per profile edge");
}

struct Rim {
    double radius;
    gp_Pnt center;
    double angle, gap;
    int tag;
};

Rim rim(const Wall& wall, const gp_Ax2& frame) {
    gp_Circ circle;
    ShapeAnalysis_CanonicalRecognition recognize(wall.edge);
    TopoDS_Vertex v = TopExp::FirstVertex(wall.edge);
    if (!v.IsSame(TopExp::LastVertex(wall.edge)) || !recognize.IsCircle(LINEAR_MM, circle))
        throw std::runtime_error("Annular meshing requires two complete circular profile edges");
    gp_Vec spoke(circle.Location(), BRep_Tool::Pnt(v));
    return {circle.Radius(), circle.Location(), std::atan2(spoke.Dot(frame.YDirection()), spoke.Dot(frame.XDirection())),
            recognize.GetGap(), wall.tag};
}

std::array<std::array<double, 3>, 2> rail_endpoints(const Solid& solid, int wall, const std::array<int, 2>& caps) {
    ShapeMap on_wall;
    TopExp::MapShapes(solid.faces[wall - 1], TopAbs_VERTEX, on_wall);
    std::array<std::array<double, 3>, 2> result;
    for (int i = 0; i < 2; ++i) {
        ShapeMap on_cap;
        TopExp::MapShapes(solid.faces[caps[i] - 1], TopAbs_VERTEX, on_cap);
        int count = 0;
        for (int j = 1; j <= on_cap.Extent(); ++j) {
            const auto& v = on_cap(j);
            if (on_wall.Contains(v)) {
                result[i] = xyz(BRep_Tool::Pnt(TopoDS::Vertex(v)));
                ++count;
            }
        }
        if (count != 1) throw std::runtime_error("Expected one annular rail endpoint on each cap");
    }
    return result;
}

template<class T> void field(std::ostream& out, const char* key, const T& value) {
    out << ",\"" << key << "\":";
    json(out, value);
}

void write_frame(std::ostream& out, const Section& s) {
    field(out, "u", xyz(s.frame.XDirection()));
    field(out, "v", xyz(s.frame.YDirection()));
    field(out, "sweep", xyz(s.sweep));
    field(out, "cap_tags", s.caps);
}

void write_annulus(std::ostream& out, const Solid& solid, const Section& s, const Options& o) {
    if (s.walls.size() != 2 || !s.walls[0].radius || !s.walls[1].radius)
        throw std::runtime_error("Annular meshing requires two concentric full cylindrical walls");
    Rim inner = rim(s.walls[0], s.frame), outer = rim(s.walls[1], s.frame);
    if (inner.radius > outer.radius) std::swap(inner, outer);
    double scale = std::max({outer.radius, std::abs(outer.center.X()), std::abs(outer.center.Y()), std::abs(outer.center.Z())});
    double roundoff = 64 * ulp(scale);
    double tolerance = std::min(LINEAR_MM, roundoff + std::min(roundoff, inner.gap + outer.gap));
    if (inner.center.Distance(outer.center) > tolerance || inner.radius >= outer.radius)
        throw std::runtime_error("Annular meshing requires concentric circles of distinct radii");
    double sectors = tau / circle_angle(outer.radius, o.chord_tolerance);
    if (!(sectors <= o.budget) || sectors >= static_cast<double>(std::numeric_limits<std::size_t>::max()))
        throw std::runtime_error("Requested chord tolerance exceeds the tetrahedron budget");
    out << "{\"center\":";
    json(out, xyz(outer.center));
    write_frame(out, s);
    field(out, "radii", std::array{inner.radius, outer.radius});
    field(out, "seam_angles", std::array{inner.angle, outer.angle});
    field(out, "minimum_sectors", static_cast<std::size_t>(std::ceil(sectors)));
    field(out, "wall_tags", std::array{inner.tag, outer.tag});
    field(out, "rails", std::array{rail_endpoints(solid, inner.tag, s.caps), rail_endpoints(solid, outer.tag, s.caps)});
    out << '}';
}

void write_cylinders(std::ostream& out, const Topology& topo, const Section& s) {
    out << ",\"cylinders\":[";
    bool first = true;
    for (const auto& wall : s.walls) {
        if (!wall.radius) continue;
        gp_Circ circle;
        if (!ShapeAnalysis_CanonicalRecognition(wall.edge).IsCircle(LINEAR_MM, circle))
            throw std::runtime_error("Quadratic prism walls require circular rims");
        const auto& cylinder = std::get<gp_Cylinder>(topo.supports[wall.tag - 1]);
        if (std::abs(circle.Radius() - wall.radius) > LINEAR_MM
            || gp_Lin(cylinder.Axis()).Distance(circle.Location()) > LINEAR_MM)
            throw std::runtime_error("Quadratic prism rim and wall must share a cylinder");
        if (!first) out << ',';
        out << '[' << wall.tag << ',';
        json(out, xyz(circle.Location()));
        out << ',';
        json(out, wall.radius);
        out << ']';
        first = false;
    }
    out << ']';
}

// In a shared-axis extrusion the cross section is constant throughout the
// common height. Split the original rims at the other body's wall crossings:
// polygonal chords alone can miss a narrow overlap between cylinders.
void check_rims(const Section& a, const Section& b, const Solid& other) {
    const gp_Dir axis(a.sweep);
    const double z0 = gp_Vec(a.frame.Location(), b.frame.Location()).Dot(axis);
    const double z1 = z0 + b.sweep.Dot(axis);
    const double lo = std::max(0., std::min(z0, z1));
    const double hi = std::min(a.sweep.Magnitude(), std::max(z0, z1));
    if (hi - lo <= LINEAR_MM) return;

    gp_Trsf shift;
    shift.SetTranslation(gp_Vec(axis) * ((lo + hi) / 2));
    IntCurvesFace_ShapeIntersector crossings;
    crossings.Load(other.shape, LINEAR_MM);
    BRepClass3d_SolidClassifier classifier(other.shape);
    for (const auto& wall : a.walls) {
        const auto edge = TopoDS::Edge(wall.edge.Moved(TopLoc_Location(shift)));
        const auto curve = BRepAdaptor_Curve(edge).ShallowCopy();
        const double first = curve->FirstParameter(), last = curve->LastParameter();
        crossings.Perform(curve, first, last);
        if (!crossings.IsDone()) throw std::runtime_error("Cannot verify prism assembly overlap");
        std::vector<double> cuts{first, last};
        for (int i = 1; i <= crossings.NbPnt(); ++i) {
            const double t = crossings.WParameter(i);
            if (t > first && t < last) cuts.push_back(t);
        }
        std::sort(cuts.begin(), cuts.end());
        for (size_t i = 1; i < cuts.size(); ++i) {
            if (cuts[i - 1] == cuts[i]) continue;
            classifier.Perform(curve->Value((cuts[i - 1] + cuts[i]) / 2), LINEAR_MM);
            if (classifier.State() == TopAbs_IN) throw std::runtime_error("Overlapping assembly solids");
            if (classifier.State() == TopAbs_UNKNOWN) throw std::runtime_error("Cannot classify prism wall");
        }
    }
}

void write_prism(std::ostream& out, const Solid& solid, const Options& o,
                 const Topology& topo, const Section& s) {
    if (o.method == "annular" || o.method == "annular-hex8") {
        write_annulus(out, solid, s, o);
        return;
    }
    double ratio = straight_ratio(s.sweep.Magnitude(), o.size);
    if (o.axial_layers > o.budget / 3 || (!o.axial_layers && ratio > o.budget / 3))
        throw std::runtime_error("Requested layer count exceeds the tetrahedron budget");
    auto layers = o.axial_layers ? o.axial_layers : static_cast<std::size_t>(std::max(1.0, std::ceil(ratio)));
    if (layers > o.budget / 3) throw std::runtime_error("Requested layer count exceeds the tetrahedron budget");
    auto budget = o.budget / (3 * layers) + 2;
    bool graded = o.method == "graded-prism" || o.method == "lattice-prism";
    Samples samples = sample(s.frame, s.walls, solid.faces[s.caps[0] - 1], o, budget, graded);
    out << "{\"origin\":";
    json(out, xyz(s.frame.Location()));
    write_frame(out, s);
    field(out, "xy", samples.xy);
    field(out, "segments", samples.segments);
    field(out, "side_tags", samples.side_tags);
    field(out, "layers", layers);
    if (graded) field(out, "planar_tags", samples.planar_tags);
    if (o.tip_spacing) field(out, "corner_indices", samples.corner_indices);
    if (o.order == 2) write_cylinders(out, topo, s);
    out << '}';
}
} // namespace

void prism(std::ostream& out, const Solid& solid, const Options& o) {
    Topology topo(solid);
    write_prism(out, solid, o, topo, find_section(solid, topo));
}

void prism_assembly(std::ostream& out, const std::vector<Solid>& solids, const Options& o) {
    std::vector<Section> sections;
    for (size_t i = 0; i < solids.size(); ++i) {
        const Topology topo(solids[i]);
        sections.push_back(find_section(solids[i], topo));
        if (i) out << ',';
        write_prism(out, solids[i], o, topo, sections[i]);
        for (size_t j = 0; j < i; ++j) {
            check_rims(sections[i], sections[j], solids[j]);
            check_rims(sections[j], sections[i], solids[i]);
        }
    }
}
} // namespace meshers_cad

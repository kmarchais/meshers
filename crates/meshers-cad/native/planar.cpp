// Copyright (c) 2026 Kevin Marchais
#include "cad.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <gp_Pln.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

namespace meshers_cad {
namespace {
using Box = std::array<int, 3>;
using Point = std::array<double, 3>;

struct Plane {
    gp_Pnt origin;
    gp_Dir normal;
    std::vector<int> vertices;
};

ShapeMap subshapes(const TopoDS_Shape& shape, TopAbs_ShapeEnum kind) {
    ShapeMap map;
    TopExp::MapShapes(shape, kind, map);
    return map;
}

std::vector<double> levels(std::vector<double> coordinates) {
    std::sort(coordinates.begin(), coordinates.end());
    std::vector<double> planes;
    for (size_t first = 0; first < coordinates.size();) {
        size_t last = first;
        while (last + 1 < coordinates.size() && coordinates[last + 1] - coordinates[last] <= LINEAR_MM)
            ++last;
        if (coordinates[last] - coordinates[first] > LINEAR_MM)
            throw std::runtime_error("Ambiguous coordinate planes in the orthogonal CAD grid");
        planes.push_back((coordinates[first] + coordinates[last]) * 0.5);
        first = last + 1;
    }
    if (planes.size() < 2)
        throw std::runtime_error("Expected a finite width in each orthogonal grid direction");
    return planes;
}

void orthogonal(std::ostream& out, const Solid& solid, const std::vector<gp_Pnt>& vertices,
                const std::vector<Plane>& faces, const std::vector<gp_Vec>& edges) {
    constexpr double angular_tol = 1e-8;
    const gp_Vec u(faces.front().normal);
    const auto perpendicular = std::find_if(faces.begin(), faces.end(), [&](const Plane& face) {
        return std::abs(u.Dot(gp_Vec(face.normal))) <= angular_tol;
    });
    if (perpendicular == faces.end())
        throw std::runtime_error("Orthogonal meshing requires three perpendicular face directions");
    const gp_Vec normal(perpendicular->normal);
    const gp_Vec v = (normal - u * normal.Dot(u)).Normalized();
    const std::array<gp_Vec, 3> frame = {u, v, u.Crossed(v)};
    const auto& origin = vertices.front();
    std::array<std::vector<double>, 3> lines;
    for (int axis = 0; axis < 3; ++axis) {
        std::vector<double> values;
        for (const auto& p : vertices)
            values.push_back(gp_Vec(origin, p).Dot(frame[axis]));
        lines[axis] = levels(values);
    }
    std::map<Box, std::vector<size_t>> groups;
    for (size_t tag = 0; tag < faces.size(); ++tag) {
        const auto& face = faces[tag];
        int axis = 0;
        const gp_Vec n(face.normal);
        for (int d = 1; d < 3; ++d)
            if (std::abs(n.Dot(frame[d])) > std::abs(n.Dot(frame[axis]))) axis = d;
        const int sign = n.Dot(frame[axis]) > 0 ? 1 : -1;
        if ((n - frame[axis] * sign).Magnitude() > angular_tol)
            throw std::runtime_error("Orthogonal meshing requires three perpendicular face directions");
        const auto& line = lines[axis];
        const double height = gp_Vec(origin, vertices[face.vertices.front()]).Dot(frame[axis]);
        const int plane = static_cast<int>(std::min_element(line.begin(), line.end(), [&](double a, double b) {
            return std::abs(a - height) < std::abs(b - height);
        }) - line.begin());
        for (int i : face.vertices)
            if (std::abs(gp_Vec(origin, vertices[i]).Dot(frame[axis]) - line[plane]) > LINEAR_MM)
                throw std::runtime_error("A planar CAD face does not match an orthogonal grid plane");
        groups[{axis, plane, sign}].push_back(tag);
    }
    for (const auto& delta : edges)
        if (std::count_if(frame.begin(), frame.end(), [&](const gp_Vec& direction) {
                return std::abs(delta.Dot(direction)) > LINEAR_MM;
            }) != 1)
            throw std::runtime_error("Orthogonal meshing requires axis-aligned trim edges");

    size_t boxes = 1;
    for (const auto& line : lines) {
        if (line.size() - 1 > 100000 / boxes)
            throw std::runtime_error("Orthogonal meshing supports at most 100,000 boxes between CAD planes");
        boxes *= line.size() - 1;
    }
    auto world = [&](Point p) {
        return origin.Translated(frame[0] * p[0] + frame[1] * p[1] + frame[2] * p[2]);
    };
    BRepClass3d_SolidClassifier classifier(solid.shape);
    std::map<Box, Point> active;
    for (int i = 0; i + 1 < static_cast<int>(lines[0].size()); ++i)
        for (int j = 0; j + 1 < static_cast<int>(lines[1].size()); ++j)
            for (int k = 0; k + 1 < static_cast<int>(lines[2].size()); ++k) {
                Box box{i, j, k};
                Point center;
                for (int d = 0; d < 3; ++d)
                    center[d] = 0.5 * (lines[d][box[d]] + lines[d][box[d] + 1]);
                classifier.Perform(world(center), LINEAR_MM);
                if (classifier.State() == TopAbs_IN) active[box] = center;
                else if (classifier.State() != TopAbs_OUT)
                    throw std::runtime_error("Could not classify an orthogonal CAD box away from the boundary");
            }
    if (active.empty()) throw std::runtime_error("No occupied boxes in the orthogonal CAD grid");

    std::vector<double> areas(faces.size(), 0.);
    std::vector<Box> occupied;
    std::vector<std::array<unsigned, 6>> tags;
    for (const auto& [box, center] : active) {
        occupied.push_back(box);
        std::array<unsigned, 6> sides{};
        for (int d = 0; d < 3; ++d) {
            for (int sign : {-1, 1}) {
                Box neighbor = box;
                neighbor[d] += sign;
                if (active.count(neighbor)) continue;
                const int plane = box[d] + (sign > 0);
                Point midpoint = center;
                midpoint[d] = lines[d][plane];
                unsigned tag = 0;
                for (const auto candidate : groups[{d, plane, sign}]) {
                    const auto state = BRepClass_FaceClassifier(solid.faces[candidate], world(midpoint), LINEAR_MM).State();
                    if (state == TopAbs_OUT) continue;
                    if (tag || state != TopAbs_IN)
                        throw std::runtime_error("meshing failed: Every exposed orthogonal grid patch must match one trimmed CAD face");
                    tag = static_cast<unsigned>(candidate + 1);
                }
                if (!tag) throw std::runtime_error("meshing failed: Missing CAD face on exposed orthogonal grid patch");
                sides[d * 2 + (sign > 0)] = tag;
                double area = 1.;
                for (int axis = 0; axis < 3; ++axis)
                    if (axis != d) area *= lines[axis][box[axis]+1] - lines[axis][box[axis]];
                areas[tag-1] += area;
            }
        }
        tags.push_back(sides);
    }
    for (size_t tag = 0; tag < faces.size(); ++tag) {
        GProp_GProps properties;
        BRepGProp::SurfaceProperties(solid.faces[tag], properties);
        if (!(areas[tag] > 0 && std::abs(areas[tag] - properties.Mass()) <= 1e-7 * properties.Mass()))
            throw std::runtime_error("meshing failed: Orthogonal grid does not cover every imported CAD face");
    }
    out << ",\"origin\":"; json(out, xyz(origin));
    out << ",\"frame\":"; json(out, std::array<Point,3>{xyz(frame[0]), xyz(frame[1]), xyz(frame[2])});
    out << ",\"planes\":"; json(out, lines);
    out << ",\"occupied\":"; json(out, occupied);
    out << ",\"tags\":"; json(out, tags);
    out << ",\"face_count\":" << faces.size();
}
} // namespace

void planar(std::ostream& out, const Solid& solid, const Options& options) {
    const bool ortho = options.method == "orthogonal";
    if (solid.faces.empty() || solid.faces.size() > 32)
        throw std::runtime_error("Planar meshing supports at most 32 CAD faces");
    const auto vertex_map = subshapes(solid.shape, TopAbs_VERTEX);
    std::vector<gp_Pnt> vertices;
    for (int i = 1; i <= vertex_map.Extent(); ++i)
        vertices.push_back(BRep_Tool::Pnt(TopoDS::Vertex(vertex_map(i))));
    if (vertices.empty()) throw std::runtime_error("Solid has no vertices");
    const auto edge_map = subshapes(solid.shape, TopAbs_EDGE);
    std::vector<gp_Vec> edges;
    for (int i = 1; i <= edge_map.Extent(); ++i) {
        BRepAdaptor_Curve curve(TopoDS::Edge(edge_map(i)));
        if (curve.GetType() != GeomAbs_Line)
            throw std::runtime_error(ortho ? "Orthogonal meshing requires straight trim edges" :
                "Polyhedral CAD requires straight edges and planar faces");
        edges.emplace_back(curve.Value(curve.FirstParameter()), curve.Value(curve.LastParameter()));
    }
    std::vector<Plane> planes;
    for (const auto& face : solid.faces) {
        BRepAdaptor_Surface surface(face);
        if (surface.GetType() != GeomAbs_Plane ||
            (face.Orientation() != TopAbs_FORWARD && face.Orientation() != TopAbs_REVERSED))
            throw std::runtime_error("Planar CAD requires oriented planar faces");
        const auto axes = surface.Plane().Position();
        auto n = ortho ? axes.Direction() : axes.XDirection().Crossed(axes.YDirection());
        if (face.Orientation() == TopAbs_REVERSED) n.Reverse();
        Plane plane{axes.Location(), n, {}};
        const auto incident = subshapes(face, TopAbs_VERTEX);
        bool ambiguous = false;
        for (int i = 1; i <= vertex_map.Extent(); ++i) {
            bool member = incident.Contains(vertex_map(i));
            if (member) plane.vertices.push_back(i - 1);
            if (ortho) continue;
            const double distance = gp_Vec(plane.origin, vertices[i-1]).Dot(gp_Vec(n));
            if ((member && std::abs(distance) > LINEAR_MM) || distance > LINEAR_MM)
                throw std::runtime_error("Each oriented face must support the entire convex CAD solid");
            if (!member && distance >= -LINEAR_MM) ambiguous = true;
        }
        if (ambiguous)
            throw std::runtime_error("Coplanar split faces or unresolved vertices make CAD face labels ambiguous");
        if (plane.vertices.empty()) throw std::runtime_error("CAD face has no vertices");
        planes.push_back(plane);
    }
    GProp_GProps properties;
    BRepGProp::VolumeProperties(solid.shape, properties, true);
    if (!(std::isfinite(properties.Mass()) && properties.Mass() > 0.))
        throw std::runtime_error("Expected a positive signed CAD volume");
    out << "{\"cad_volume\":"; json(out, properties.Mass());
    if (ortho) {
        orthogonal(out, solid, vertices, planes, edges);
    } else {
        std::vector<Point> points, origins, normals;
        std::vector<std::vector<int>> corners;
        for (const auto& p : vertices) points.push_back(xyz(p));
        for (const auto& face : planes) {
            origins.push_back(xyz(face.origin));
            normals.push_back(xyz(face.normal));
            corners.push_back(face.vertices);
        }
        out << ",\"points\":"; json(out, points);
        out << ",\"origins\":"; json(out, origins);
        out << ",\"normals\":"; json(out, normals);
        out << ",\"face_vertices\":"; json(out, corners);
    }
    out << '}';
}

void orthogonal_assembly(std::ostream& out, const std::vector<Solid>& solids) {
    constexpr double angular_tol = 1e-8;
    struct Parsed {
        std::vector<gp_Pnt> vertices;
        std::vector<Plane> faces;
        std::vector<gp_Vec> edges;
        double cad_volume;
    };
    std::vector<Parsed> parsed;
    parsed.reserve(solids.size());
    for (const auto& solid : solids) {
        if (solid.faces.empty() || solid.faces.size() > 32)
            throw std::runtime_error("Orthogonal assembly supports at most 32 CAD faces per solid");
        const auto vertex_map = subshapes(solid.shape, TopAbs_VERTEX);
        std::vector<gp_Pnt> vertices;
        for (int i = 1; i <= vertex_map.Extent(); ++i)
            vertices.push_back(BRep_Tool::Pnt(TopoDS::Vertex(vertex_map(i))));
        if (vertices.empty()) throw std::runtime_error("Solid has no vertices");
        const auto edge_map = subshapes(solid.shape, TopAbs_EDGE);
        std::vector<gp_Vec> edges;
        for (int i = 1; i <= edge_map.Extent(); ++i) {
            BRepAdaptor_Curve curve(TopoDS::Edge(edge_map(i)));
            if (curve.GetType() != GeomAbs_Line)
                throw std::runtime_error("Orthogonal assembly requires straight trim edges");
            edges.emplace_back(curve.Value(curve.FirstParameter()), curve.Value(curve.LastParameter()));
        }
        std::vector<Plane> faces;
        for (const auto& face : solid.faces) {
            BRepAdaptor_Surface surface(face);
            if (surface.GetType() != GeomAbs_Plane ||
                (face.Orientation() != TopAbs_FORWARD && face.Orientation() != TopAbs_REVERSED))
                throw std::runtime_error("Orthogonal assembly requires oriented planar faces");
            const auto axes = surface.Plane().Position();
            auto n = axes.Direction();
            if (face.Orientation() == TopAbs_REVERSED) n.Reverse();
            Plane plane{axes.Location(), n, {}};
            const auto incident = subshapes(face, TopAbs_VERTEX);
            for (int i = 1; i <= vertex_map.Extent(); ++i)
                if (incident.Contains(vertex_map(i))) plane.vertices.push_back(i - 1);
            if (plane.vertices.empty()) throw std::runtime_error("CAD face has no vertices");
            faces.push_back(std::move(plane));
        }
        GProp_GProps properties;
        BRepGProp::VolumeProperties(solid.shape, properties, true);
        if (!(std::isfinite(properties.Mass()) && properties.Mass() > 0.))
            throw std::runtime_error("Expected a positive signed CAD volume");
        parsed.push_back({std::move(vertices), std::move(faces), std::move(edges), properties.Mass()});
    }

    const gp_Vec u(parsed.front().faces.front().normal);
    bool found_perp = false;
    gp_Vec v;
    for (const auto& body : parsed) {
        for (const auto& face : body.faces) {
            if (std::abs(u.Dot(gp_Vec(face.normal))) <= angular_tol) {
                const gp_Vec normal(face.normal);
                v = (normal - u * normal.Dot(u)).Normalized();
                found_perp = true;
                break;
            }
        }
        if (found_perp) break;
    }
    if (!found_perp)
        throw std::runtime_error("Orthogonal assembly requires three perpendicular face directions");
    const std::array<gp_Vec, 3> frame = {u, v, u.Crossed(v)};
    const auto& origin = parsed.front().vertices.front();

    std::array<std::vector<double>, 3> lines;
    for (int axis = 0; axis < 3; ++axis) {
        std::vector<double> values;
        for (const auto& body : parsed)
            for (const auto& p : body.vertices)
                values.push_back(gp_Vec(origin, p).Dot(frame[axis]));
        lines[axis] = levels(std::move(values));
    }

    std::vector<std::map<Box, std::vector<size_t>>> groups(solids.size());
    for (size_t s = 0; s < parsed.size(); ++s) {
        const auto& body = parsed[s];
        for (size_t tag = 0; tag < body.faces.size(); ++tag) {
            const auto& face = body.faces[tag];
            int axis = 0;
            const gp_Vec n(face.normal);
            for (int d = 1; d < 3; ++d)
                if (std::abs(n.Dot(frame[d])) > std::abs(n.Dot(frame[axis]))) axis = d;
            const int sign = n.Dot(frame[axis]) > 0 ? 1 : -1;
            if ((n - frame[axis] * sign).Magnitude() > angular_tol)
                throw std::runtime_error("Orthogonal assembly requires three shared perpendicular face directions");
            const auto& line = lines[axis];
            const double height = gp_Vec(origin, body.vertices[face.vertices.front()]).Dot(frame[axis]);
            const int plane = static_cast<int>(std::min_element(line.begin(), line.end(), [&](double a, double b) {
                return std::abs(a - height) < std::abs(b - height);
            }) - line.begin());
            for (int i : face.vertices)
                if (std::abs(gp_Vec(origin, body.vertices[i]).Dot(frame[axis]) - line[plane]) > LINEAR_MM)
                    throw std::runtime_error("A planar CAD face does not match an orthogonal assembly plane");
            groups[s][{axis, plane, sign}].push_back(tag);
        }
        for (const auto& delta : body.edges)
            if (std::count_if(frame.begin(), frame.end(), [&](const gp_Vec& direction) {
                    return std::abs(delta.Dot(direction)) > LINEAR_MM;
                }) != 1)
                throw std::runtime_error("Orthogonal assembly requires axis-aligned trim edges in the shared frame");
    }

    size_t boxes = 1;
    for (const auto& line : lines) {
        if (line.size() - 1 > 100000 / boxes)
            throw std::runtime_error("Orthogonal assembly supports at most 100,000 boxes between CAD planes");
        boxes *= line.size() - 1;
    }
    auto world = [&](Point p) {
        return origin.Translated(frame[0] * p[0] + frame[1] * p[1] + frame[2] * p[2]);
    };

    std::vector<std::unique_ptr<BRepClass3d_SolidClassifier>> classifiers;
    classifiers.reserve(solids.size());
    for (const auto& solid : solids)
        classifiers.push_back(std::make_unique<BRepClass3d_SolidClassifier>(solid.shape));

    struct Cell {
        size_t owner;
        Point center;
    };
    std::map<Box, Cell> active;
    std::vector<double> solid_volumes(solids.size(), 0.);
    for (int i = 0; i + 1 < static_cast<int>(lines[0].size()); ++i)
        for (int j = 0; j + 1 < static_cast<int>(lines[1].size()); ++j)
            for (int k = 0; k + 1 < static_cast<int>(lines[2].size()); ++k) {
                Box box{i, j, k};
                Point center;
                double vol = 1.;
                for (int d = 0; d < 3; ++d) {
                    center[d] = 0.5 * (lines[d][box[d]] + lines[d][box[d] + 1]);
                    vol *= lines[d][box[d] + 1] - lines[d][box[d]];
                }
                const gp_Pnt p = world(center);
                size_t owner = solids.size();
                for (size_t s = 0; s < solids.size(); ++s) {
                    classifiers[s]->Perform(p, LINEAR_MM);
                    const auto state = classifiers[s]->State();
                    if (state == TopAbs_IN) {
                        if (owner != solids.size())
                            throw std::runtime_error("Overlapping assembly solids");
                        owner = s;
                    } else if (state != TopAbs_OUT) {
                        throw std::runtime_error("Could not classify an orthogonal assembly box away from the boundary");
                    }
                }
                if (owner != solids.size()) {
                    active[box] = {owner, center};
                    solid_volumes[owner] += vol;
                }
            }
    for (size_t s = 0; s < solids.size(); ++s) {
        if (!(solid_volumes[s] > 0 &&
              std::abs(solid_volumes[s] - parsed[s].cad_volume) <= 1e-7 * parsed[s].cad_volume))
            throw std::runtime_error("meshing failed: Orthogonal assembly grid does not conserve solid volume");
    }

    std::vector<std::vector<double>> areas;
    std::vector<size_t> face_counts;
    for (const auto& solid : solids) {
        areas.emplace_back(solid.faces.size(), 0.);
        face_counts.push_back(solid.faces.size());
    }
    std::vector<Box> occupied;
    std::vector<size_t> owners;
    std::vector<std::array<unsigned, 6>> tags;
    occupied.reserve(active.size());
    owners.reserve(active.size());
    tags.reserve(active.size());
    for (const auto& [box, cell] : active) {
        occupied.push_back(box);
        owners.push_back(cell.owner);
        std::array<unsigned, 6> sides{};
        for (int d = 0; d < 3; ++d) {
            for (int sign : {-1, 1}) {
                Box neighbor = box;
                neighbor[d] += sign;
                auto it = active.find(neighbor);
                if (it != active.end() && it->second.owner == cell.owner) continue;
                const int plane = box[d] + (sign > 0);
                Point midpoint = cell.center;
                midpoint[d] = lines[d][plane];
                unsigned tag = 0;
                for (const auto candidate : groups[cell.owner][{d, plane, sign}]) {
                    const auto state =
                        BRepClass_FaceClassifier(solids[cell.owner].faces[candidate], world(midpoint), LINEAR_MM).State();
                    if (state == TopAbs_OUT) continue;
                    if (tag || state != TopAbs_IN)
                        throw std::runtime_error("meshing failed: Every exposed assembly grid patch must match one trimmed CAD face");
                    tag = static_cast<unsigned>(candidate + 1);
                }
                if (!tag)
                    throw std::runtime_error("meshing failed: Missing CAD face on exposed assembly grid patch");
                sides[d * 2 + (sign > 0)] = tag;
                double area = 1.;
                for (int axis = 0; axis < 3; ++axis)
                    if (axis != d) area *= lines[axis][box[axis] + 1] - lines[axis][box[axis]];
                areas[cell.owner][tag - 1] += area;
            }
        }
        tags.push_back(sides);
    }
    for (size_t s = 0; s < solids.size(); ++s) {
        for (size_t tag = 0; tag < solids[s].faces.size(); ++tag) {
            GProp_GProps properties;
            BRepGProp::SurfaceProperties(solids[s].faces[tag], properties);
            if (!(areas[s][tag] > 0 && std::abs(areas[s][tag] - properties.Mass()) <= 1e-7 * properties.Mass()))
                throw std::runtime_error("meshing failed: Orthogonal assembly does not cover every imported CAD face");
        }
    }
    out << "{\"kind\":\"orthogonal\",\"origin\":"; json(out, xyz(origin));
    out << ",\"frame\":"; json(out, std::array<Point, 3>{xyz(frame[0]), xyz(frame[1]), xyz(frame[2])});
    out << ",\"planes\":"; json(out, lines);
    out << ",\"face_counts\":"; json(out, face_counts);
    out << ",\"occupied\":"; json(out, occupied);
    out << ",\"owners\":"; json(out, owners);
    out << ",\"tags\":"; json(out, tags);
    out << '}';
}
} // namespace meshers_cad

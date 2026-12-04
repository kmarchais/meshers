// Copyright (c) 2026 Kevin Marchais
#pragma once

#include "cad.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GCPnts_UniformAbscissa.hxx>
#include <ShapeAnalysis_CanonicalRecognition.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Lin.hxx>

#include <algorithm>
#include <limits>
#include <map>
#include <set>

namespace meshers_cad::prism_detail {
constexpr double angular_tolerance = 1e-9;
const double tau = 2 * std::acos(-1.0);

struct Wall {
    TopoDS_Edge edge;
    double radius; // Zero on planar walls.
    int tag;
};

inline double straight_ratio(double length, double size) {
    return length / size - std::min(1e-8 / size, 1e-7);
}

inline double circle_angle(double radius, double chord_tolerance) {
    if (chord_tolerance == 0) return tau / 24;
    return 4 * std::asin(std::sqrt(std::min(0.25, 0.5 * (chord_tolerance / radius))));
}

inline double ulp(double positive) {
    return std::nextafter(positive, std::numeric_limits<double>::infinity()) - positive;
}

inline int intervals(double ratio, std::size_t remaining) {
    // UniformAbscissa takes a signed integer count including both endpoints.
    if (!remaining || !(ratio <= remaining && ratio <= std::numeric_limits<int>::max() - 1))
        throw std::runtime_error("Sampling the CAD boundary would exceed the tetrahedron budget");
    return std::max(1, static_cast<int>(std::ceil(ratio)));
}

inline void uniform_points(std::vector<gp_Pnt>& points, const BRepAdaptor_Curve& curve,
                           int count, double first, double last) {
    GCPnts_UniformAbscissa samples(curve, count + 1, first, last);
    if (!samples.IsDone() || samples.NbPoints() != count + 1)
        throw std::runtime_error("OpenCASCADE could not sample a CAD profile edge");
    for (int i = 2; i <= count; ++i) points.push_back(curve.Value(samples.Parameter(i)));
}

inline void graded_points(std::vector<gp_Pnt>& points, const BRepAdaptor_Curve& curve,
                          double length, double size, double a, double b, double growth,
                          std::size_t remaining) {
    // Integrate 1/h along each linear ramp and invert it at equal intervals.
    if (growth * length <= std::sqrt(std::numeric_limits<double>::epsilon()) * std::min(a, b))
        a = b = size = std::min(a, b);
    double peak = std::min({size, (a + b + growth * length) / 2,
                           a + growth * length, b + growth * length});
    a = std::min(a, peak);
    b = std::min(b, peak);
    double left = std::log(peak / a) / growth, right = std::log(peak / b) / growth;
    double plateau = std::max(0.0, length - (peak - a) / growth - (peak - b) / growth);
    double total = left + plateau / peak + right;
    int count = intervals(total, remaining);
    for (int i = 1; i < count; ++i) {
        double t = total * i / count;
        double distance;
        if (t < left) distance = a * std::expm1(t * growth) / growth;
        else if (total - t < right) distance = length - b * std::expm1((total - t) * growth) / growth;
        else distance = (peak - a) / growth + (t - left) * peak;
        GCPnts_AbscissaPoint sample(curve, distance, curve.FirstParameter());
        if (!sample.IsDone()) throw std::runtime_error("OpenCASCADE could not sample a graded straight edge");
        points.push_back(curve.Value(sample.Parameter()));
    }
}

using Anchors = std::map<int, std::vector<double>>;

inline Anchors ligament_parameters(const std::vector<Wall>& walls, double size) {
    struct Ring {
        const Wall* wall;
        gp_Circ circle;
        double left;
    };
    std::vector<Ring> rings;
    for (const auto& wall : walls) {
        gp_Circ circle;
        if (wall.radius && TopExp::FirstVertex(wall.edge).IsSame(TopExp::LastVertex(wall.edge))
            && ShapeAnalysis_CanonicalRecognition(wall.edge).IsCircle(LINEAR_MM, circle))
            rings.push_back({&wall, circle, circle.Location().X() - circle.Radius()});
    }
    std::stable_sort(rings.begin(), rings.end(), [](const Ring& a, const Ring& b) { return a.left < b.left; });
    Anchors anchors;
    for (auto i = rings.begin(); i != rings.end(); ++i) {
        for (auto j = i + 1; j != rings.end(); ++j) {
            if (j->left > i->circle.Location().X() + i->circle.Radius() + size + LINEAR_MM) break;
            double gap = i->circle.Location().Distance(j->circle.Location()) - i->circle.Radius() - j->circle.Radius();
            if (!(gap > LINEAR_MM && gap < size)) continue;
            BRepExtrema_DistShapeShape closest(i->wall->edge, j->wall->edge);
            if (!closest.IsDone() || closest.NbSolution() != 1) continue;
            double t;
            if (closest.SupportTypeShape1(1) == BRepExtrema_IsOnEdge) {
                closest.ParOnEdgeS1(1, t);
                anchors[i->wall->tag].push_back(t);
            }
            if (closest.SupportTypeShape2(1) == BRepExtrema_IsOnEdge) {
                closest.ParOnEdgeS2(1, t);
                anchors[j->wall->tag].push_back(t);
            }
        }
    }
    return anchors;
}

inline void ligament_points(std::vector<gp_Pnt>& points, const BRepAdaptor_Curve& curve,
                            std::vector<double> anchors, double spacing, std::size_t remaining) {
    double first = curve.FirstParameter(), last = curve.LastParameter();
    std::vector<double> cuts{first};
    std::sort(anchors.begin(), anchors.end());
    for (double t : anchors) {
        double left = GCPnts_AbscissaPoint::Length(curve, cuts.back(), t);
        double right = GCPnts_AbscissaPoint::Length(curve, t, last);
        if (std::min(left, right) >= std::max(LINEAR_MM, spacing / 2)) cuts.push_back(t);
    }
    cuts.push_back(last);
    for (std::size_t i = 1; i < cuts.size(); ++i) {
        double lo = cuts[i - 1], hi = cuts[i];
        int n = intervals(GCPnts_AbscissaPoint::Length(curve, lo, hi) / spacing, remaining);
        remaining -= n;
        if (i > 1) points.push_back(curve.Value(lo));
        uniform_points(points, curve, n, lo, hi);
    }
}

inline std::vector<gp_Pnt> interior_points(const Wall& wall, const Options& o,
                                            double a, double b, const Anchors& anchors,
                                            std::size_t remaining) {
    BRepAdaptor_Curve curve(wall.edge);
    ShapeAnalysis_CanonicalRecognition recognize(wall.edge);
    gp_Lin line;
    gp_Circ circle;
    bool valid = wall.radius ? recognize.IsCircle(LINEAR_MM, circle) : recognize.IsLine(LINEAR_MM, line);
    if (!valid) throw std::runtime_error("The CAD profile requires straight or circular edges");
    double length = GCPnts_AbscissaPoint::Length(curve);
    double count = std::max(1.0, straight_ratio(length, o.size));
    std::vector<gp_Pnt> points;
    if (wall.radius) {
        double spacing = std::min(o.size, wall.radius * circle_angle(wall.radius, o.chord_tolerance));
        auto where = anchors.find(wall.tag);
        if (where != anchors.end()) {
            ligament_points(points, curve, where->second, spacing, remaining);
            return points;
        }
        count = std::max(2.0, length / spacing);
        // Exchange noise can move a semicircle a few ULPs above 12 intervals.
        if (!o.chord_tolerance && spacing < o.size && std::isfinite(count))
            count = std::max({2.0, length / o.size, count - 8 * ulp(count)});
    } else if (std::min(a, b) < o.size) {
        double growth = o.tip_spacing ? o.tip_growth : (o.rim_growth ? o.rim_growth : 0.5);
        graded_points(points, curve, length, o.size, a, b, growth, remaining);
        return points;
    }
    uniform_points(points, curve, intervals(count, remaining), curve.FirstParameter(), curve.LastParameter());
    return points;
}

inline std::vector<TopoDS_Vertex> reentrant_vertices(const TopoDS_Face& cap, const std::vector<Wall>& walls) {
    for (const auto& wall : walls)
        if (wall.radius) throw std::runtime_error("Reentrant sizing requires a polygonal prism cap");
    TopoDS_Wire outer = BRepTools::OuterWire(cap);
    TopTools_IndexedMapOfShape wires;
    TopExp::MapShapes(cap, TopAbs_WIRE, wires);
    std::vector<TopoDS_Vertex> tips;
    for (int w = 1; w <= wires.Extent(); ++w) {
        const auto& wire = TopoDS::Wire(wires(w));
        std::vector<TopoDS_Vertex> loop;
        for (BRepTools_WireExplorer it(wire, cap); it.More(); it.Next()) loop.push_back(it.CurrentVertex());
        TopTools_IndexedMapOfShape edges;
        TopExp::MapShapes(wire, TopAbs_EDGE, edges);
        if (loop.empty() || loop.size() != static_cast<std::size_t>(edges.Extent()))
            throw std::runtime_error("Corner sizing requires a closed polygonal CAD wire");
        gp_Pnt origin = BRep_Tool::Pnt(loop.front());
        gp_Vec normal;
        std::vector<gp_Vec> sides;
        for (std::size_t i = 0; i < loop.size(); ++i) {
            gp_Pnt p = BRep_Tool::Pnt(loop[i]);
            sides.emplace_back(p, BRep_Tool::Pnt(loop[(i + 1) % loop.size()]));
            normal += gp_Vec(origin, p).Crossed(sides.back());
        }
        if (!wire.IsSame(outer)) normal.Reverse();
        for (std::size_t i = 0; i < loop.size(); ++i) {
            const auto& prev = sides[(i + sides.size() - 1) % sides.size()];
            double scale = prev.Magnitude() * sides[i].Magnitude() * normal.Magnitude();
            if (prev.Crossed(sides[i]).Dot(normal) < -angular_tolerance * scale) tips.push_back(loop[i]);
        }
    }
    return tips;
}

struct Samples {
    std::vector<std::array<double, 2>> xy;
    std::vector<std::array<std::size_t, 2>> segments;
    std::vector<int> side_tags, planar_tags;
    std::vector<std::size_t> corner_indices;
};

inline Samples sample(const gp_Ax2& frame, const std::vector<Wall>& walls, const TopoDS_Face& cap,
                      const Options& o, std::size_t budget, bool graded) {
    Samples result;
    TopTools_IndexedMapOfShape vertices;
    std::map<int, double> end_sizes;
    std::map<int, std::size_t> ids;
    auto add_point = [&](const gp_Pnt& p) {
        gp_Vec offset(frame.Location(), p);
        result.xy.push_back({offset.Dot(frame.XDirection()), offset.Dot(frame.YDirection())});
        return result.xy.size() - 1;
    };
    auto endpoint = [&](const TopoDS_Vertex& v) {
        int key = vertices.Add(v);
        auto it = ids.find(key);
        if (it != ids.end()) return it->second;
        return ids.emplace(key, add_point(BRep_Tool::Pnt(v))).first->second;
    };
    if (graded) {
        for (const auto& wall : walls) {
            if (!wall.radius) {
                result.planar_tags.push_back(wall.tag);
                continue;
            }
            double spacing = std::min(o.size, wall.radius * circle_angle(wall.radius, o.chord_tolerance));
            for (const auto& v : {TopExp::FirstVertex(wall.edge), TopExp::LastVertex(wall.edge)}) {
                auto where = end_sizes.emplace(vertices.Add(v), spacing).first;
                where->second = std::min(where->second, spacing);
            }
        }
    }
    Anchors anchors;
    if (o.rim_growth) anchors = ligament_parameters(walls, o.size);
    std::vector<TopoDS_Vertex> tips;
    if (o.tip_spacing) {
        tips = reentrant_vertices(cap, walls);
        for (const auto& v : tips) end_sizes[vertices.Add(v)] = o.tip_spacing;
    }
    auto spacing = [&](const TopoDS_Vertex& v) {
        auto it = end_sizes.find(vertices.FindIndex(v));
        return it == end_sizes.end() ? o.size : it->second;
    };
    for (const auto& wall : walls) {
        auto lo = TopExp::FirstVertex(wall.edge), hi = TopExp::LastVertex(wall.edge);
        std::size_t previous = endpoint(lo);
        auto connect = [&](std::size_t next) {
            result.segments.push_back({previous, next});
            result.side_tags.push_back(wall.tag);
            previous = next;
        };
        auto points = interior_points(wall, o, spacing(lo), spacing(hi), anchors, budget - result.segments.size());
        for (const auto& p : points) connect(add_point(p));
        connect(endpoint(hi));
    }
    std::vector<int> degree(result.xy.size());
    for (const auto& pair : result.segments) {
        ++degree[pair[0]];
        ++degree[pair[1]];
    }
    if (degree.empty() || std::any_of(degree.begin(), degree.end(), [](int n) { return n != 2; })
        || std::set<std::array<double, 2>>(result.xy.begin(), result.xy.end()).size() != result.xy.size())
        throw std::runtime_error("CAD profile edges must form disjoint closed loops");
    for (const auto& v : tips) result.corner_indices.push_back(ids.at(vertices.FindIndex(v)));
    return result;
}
} // namespace meshers_cad::prism_detail

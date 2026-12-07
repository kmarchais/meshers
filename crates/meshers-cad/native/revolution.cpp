// Copyright (c) 2026 Kevin Marchais

#include "cad.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Curve2d.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Check.hxx>
#include <BRep_Tool.hxx>
#include <GC_MakeSegment.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <gp_Circ.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Torus.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <vector>

namespace meshers_cad {
namespace {

constexpr double tau = 6.2831853071795864769;
constexpr double angle_tolerance = 1e-9;
constexpr double axis_tolerance_mm = 1e-9;
constexpr double coaxial_tolerance_mm = 1e-8;

struct Generator {
    GeomAdaptor_Curve curve;
    std::array<int, 2> rims;
};

std::optional<gp_Ax1> rotation_axis(const BRepAdaptor_Surface& surface) {
    switch (surface.GetType()) {
    case GeomAbs_Plane: return std::nullopt;
    case GeomAbs_Cylinder: return surface.Cylinder().Axis();
    case GeomAbs_Cone: return surface.Cone().Axis();
    case GeomAbs_Torus: return surface.Torus().Axis();
    case GeomAbs_SurfaceOfRevolution: return surface.AxeOfRevolution();
    default: throw std::runtime_error("Expected a plane or an exact surface of revolution");
    }
}

Generator annular_face(const TopoDS_Face& face, const BRepAdaptor_Surface& surface,
                       const gp_Ax2& frame, const TopTools_IndexedMapOfShape& edges) {
    if (!surface.Plane().Axis().Direction().IsParallel(frame.Direction(), angle_tolerance))
        throw std::runtime_error("Each planar face must be perpendicular to the rotation axis");

    TopTools_IndexedMapOfShape rings;
    TopExp::MapShapes(face, TopAbs_EDGE, rings);
    std::vector<std::pair<gp_Pnt, int>> rims;
    for (int i = 1; i <= rings.Extent(); ++i) {
        const auto& edge = TopoDS::Edge(rings(i));
        BRepAdaptor_Curve2d trim(edge, face);
        if (trim.GetType() != GeomAbs_Circle || !BRep_Tool::IsClosed(edge) ||
            std::abs(trim.LastParameter() - trim.FirstParameter() - tau) > angle_tolerance)
            throw std::runtime_error("A planar revolution face requires complete circular rims");
        const auto circle = trim.Circle();
        const auto center = surface.Value(circle.Location().X(), circle.Location().Y());
        if (gp_Lin(frame.Axis()).Distance(center) >
                std::min(coaxial_tolerance_mm, BRep_Tool::Tolerance(face)) ||
            circle.Radius() <= LINEAR_MM)
            throw std::runtime_error("Planar rims must be concentric and clear of the rotation axis");
        rims.emplace_back(center.Translated(gp_Vec(frame.XDirection()) * circle.Radius()),
                          edges.FindIndex(edge));
    }
    if (rims.size() != 2 || rims[0].first.Distance(rims[1].first) <= LINEAR_MM)
        throw std::runtime_error("Each planar face must be an annulus strictly clear of the rotation axis");
    return {GeomAdaptor_Curve(GC_MakeSegment(rims[0].first, rims[1].first).Value()),
            {rims[0].second, rims[1].second}};
}

Generator revolved_face(const TopoDS_Face& face, const TopTools_IndexedMapOfShape& edges) {
    // Count occurrences, including the second pcurve of each periodic seam.
    std::vector<std::pair<double, int>> rims, seams;
    for (TopExp_Explorer ex(face, TopAbs_EDGE); ex.More(); ex.Next()) {
        const auto& edge = TopoDS::Edge(ex.Current());
        BRepAdaptor_Curve2d trim(edge, face);
        if (trim.GetType() != GeomAbs_Line &&
            !(trim.GetType() == GeomAbs_BSplineCurve && trim.NbPoles() == 2 && !trim.IsPeriodic()))
            throw std::runtime_error("Revolution faces require straight isoparametric trims");
        const auto a = trim.Value(trim.FirstParameter());
        const auto b = trim.Value(trim.LastParameter());
        const auto du = std::abs(a.X() - b.X());
        const int key = edges.FindIndex(edge);
        if (std::abs(du - tau) <= angle_tolerance && std::abs(a.Y() - b.Y()) <= axis_tolerance_mm) {
            rims.emplace_back((a.Y() + b.Y()) / 2, key);
        } else if (du <= angle_tolerance && BRep_Tool::IsClosed(edge, face)) {
            seams.emplace_back((a.X() + b.X()) / 2, key);
        } else {
            throw std::runtime_error("A revolution face must span a full turn between circular rims");
        }
    }
    if (rims.size() != 2 || seams.size() != 2)
        throw std::runtime_error("Expected two circular rims and one periodic meridian seam");
    std::sort(seams.begin(), seams.end());
    std::sort(rims.begin(), rims.end());
    if (seams[0].second != seams[1].second ||
        std::abs(seams[1].first - seams[0].first - tau) > angle_tolerance)
        throw std::runtime_error("Expected a full-period meridian seam");
    auto iso = BRep_Tool::Surface(face)->UIso(seams[0].first);
    return {GeomAdaptor_Curve(iso, rims[0].first, rims[1].first), {rims[0].second, rims[1].second}};
}

gp_Vec spoke(const gp_Ax2& frame, const gp_Pnt& p) {
    const gp_Vec offset(frame.Location(), p), axial(frame.Direction());
    return offset - axial * offset.Dot(axial);
}

double azimuth(const gp_Ax2& frame, const gp_Vec& direction) {
    return std::atan2(direction.Dot(gp_Vec(frame.YDirection())),
                      direction.Dot(gp_Vec(frame.XDirection())));
}

double seam_angle(const gp_Ax2& frame, const GeomAdaptor_Curve& curve, bool single_face) {
    const double first = curve.FirstParameter(), last = curve.LastParameter();
    const auto start = spoke(frame, curve.Value(first));
    if (start.Magnitude() <= LINEAR_MM)
        throw std::runtime_error("The solid must be strictly clear of the rotation axis");
    const gp_Dir radial(start), normal = frame.Direction().Crossed(radial);
    if (curve.GetType() == GeomAbs_Line) {
        const auto end = spoke(frame, curve.Value(last));
        if (end.Dot(gp_Vec(radial)) <= LINEAR_MM || std::abs(end.Dot(gp_Vec(normal))) > axis_tolerance_mm)
            throw std::runtime_error("A straight generator must stay in one half-plane clear of the rotation axis");
    } else if (single_face && curve.GetType() == GeomAbs_Circle &&
               std::abs(last - first - tau) <= angle_tolerance) {
        const auto circle = curve.Circle();
        const auto center = spoke(frame, circle.Location());
        if (!circle.Axis().Direction().IsParallel(normal, angle_tolerance) ||
            std::abs(center.Dot(gp_Vec(normal))) > axis_tolerance_mm ||
            center.Dot(gp_Vec(radial)) - circle.Radius() <= LINEAR_MM)
            throw std::runtime_error("The circular meridian must form a ring torus strictly clear of the axis");
    } else {
        throw std::runtime_error("Expected straight sleeve generators or one full circular ring-torus generator");
    }
    return azimuth(frame, start);
}

struct Profile {
    gp_Ax2 frame;
    std::vector<Generator> generators;
    std::vector<double> seams;
};

Profile profile(const Solid& solid) {
    std::optional<gp_Ax1> axis;
    for (const auto& face : solid.faces) {
        axis = rotation_axis(BRepAdaptor_Surface(face));
        if (axis) break;
    }
    if (!axis)
        throw std::runtime_error("Expected a curved face defining an unambiguous rotation axis");

    TopTools_IndexedMapOfShape edges;
    TopExp::MapShapes(solid.shape, TopAbs_EDGE, edges);
    Profile result{gp_Ax2(axis->Location(), axis->Direction()), {}, {0.0}};
    std::vector<double> angles;
    for (const auto& face : solid.faces) {
        BRepAdaptor_Surface surface(face);
        auto other = rotation_axis(surface);
        if (!other) {
            result.generators.push_back(annular_face(face, surface, result.frame, edges));
            continue;
        }
        if (!axis->Direction().IsParallel(other->Direction(), angle_tolerance) ||
            gp_Lin(*axis).Distance(other->Location()) >
                std::min(coaxial_tolerance_mm, BRep_Tool::Tolerance(face)))
            throw std::runtime_error("All curved CAD faces must share one rotation axis");
        auto generator = revolved_face(face, edges);
        angles.push_back(seam_angle(result.frame, generator.curve, solid.faces.size() == 1));
        result.generators.push_back(generator);
    }
    const double cut = angles.front();
    result.frame.Rotate(*axis, cut);
    for (auto& angle : angles) {
        angle = std::fmod(angle - cut, tau);
        if (angle < 0) angle += tau;
    }
    std::sort(angles.begin(), angles.end());
    for (auto angle : angles) {
        if (angle - result.seams.back() > angle_tolerance && tau - angle > angle_tolerance)
            result.seams.push_back(angle);
    }
    return result;
}

std::size_t circle_sectors(double radius, double tolerance, std::size_t budget) {
    // Invert sag = 2 R sin²(angle / 4) without loss at small tolerances.
    const double angle = tolerance == 0 ? tau / 24 :
        4 * std::asin(std::sqrt(std::min(0.25, 0.5 * (tolerance / radius))));
    const double count = std::ceil(tau / angle);
    if (!std::isfinite(count) || count > static_cast<long double>(budget))
        throw std::runtime_error("Requested chord tolerance exceeds the tetrahedron budget");
    return static_cast<std::size_t>(count);
}

std::vector<std::size_t> sample_counts(const Profile& profile, const Options& o) {
    // A B-vertex section needs at least B-2 triangles, each swept into
    // three tetrahedra in each of at least three angular sectors.
    std::size_t remaining = 2 + o.budget / 9;
    std::vector<std::size_t> counts;
    for (const auto& generator : profile.generators) {
        const auto& curve = generator.curve;
        double length = curve.LastParameter() - curve.FirstParameter();
        std::size_t minimum = 1;
        if (curve.GetType() == GeomAbs_Circle) {
            const double radius = curve.Circle().Radius();
            length *= radius;
            minimum = o.chord_tolerance == 0 ? 32 : circle_sectors(radius, o.chord_tolerance, o.budget);
        }
        const double count = std::max<double>(minimum, std::ceil(length / o.size));
        if (count > remaining)
            throw std::runtime_error("Sampling the CAD meridian would exceed the tetrahedron budget");
        counts.push_back(static_cast<std::size_t>(count));
        remaining -= counts.back();
    }
    return counts;
}

using Rz = std::array<double, 2>;
using Segment = std::array<std::size_t, 2>;

Rz section_point(const gp_Ax2& frame, const gp_Pnt& p) {
    return {gp_Lin(frame.Axis()).Distance(p), gp_Vec(frame.Location(), p).Dot(gp_Vec(frame.Direction()))};
}

double distance(const Rz& a, const Rz& b) {
    return std::hypot(a[0] - b[0], a[1] - b[1]);
}

struct Samples {
    std::vector<Rz> rz;
    std::vector<Segment> segments;
    std::vector<std::size_t> tags;
};

Samples sample(const Profile& profile, const std::vector<std::size_t>& counts) {
    Samples samples;
    std::map<int, std::size_t> rim_nodes;
    for (std::size_t face = 0; face < counts.size(); ++face) {
        const auto& generator = profile.generators[face];
        const auto n = counts[face];
        const auto& curve = generator.curve;
        const double start = curve.FirstParameter(), stop = curve.LastParameter();
        std::size_t previous = 0;
        for (std::size_t k = 0; k <= n; ++k) {
            const double t = k == n ? stop : start + (stop - start) * k / n;
            const auto point = section_point(profile.frame, curve.Value(t));
            auto index = samples.rz.size();
            if (k == 0 || k == n) {
                auto entry = rim_nodes.emplace(generator.rims[k == n], index);
                index = entry.first->second;
                if (!entry.second && distance(samples.rz[index], point) > LINEAR_MM)
                    throw std::runtime_error("Adjacent CAD faces disagree at their shared circular rim");
            }
            if (index == samples.rz.size()) samples.rz.push_back(point);
            if (k > 0) {
                samples.segments.push_back({previous, index});
                samples.tags.push_back(face + 1);
            }
            previous = index;
        }
    }
    std::vector<std::size_t> degrees(samples.rz.size());
    for (const auto& edge : samples.segments) {
        ++degrees[edge[0]];
        ++degrees[edge[1]];
    }
    if (std::set<Rz>(samples.rz.begin(), samples.rz.end()).size() != samples.rz.size() ||
        !std::all_of(degrees.begin(), degrees.end(), [](auto degree) { return degree == 2; }))
        throw std::runtime_error("CAD meridian segments must form disjoint closed loops");
    return samples;
}

// Sewing can move the periodic trim. Recover its endpoints from the input face,
// accepting a shared rim phase only when every original wall agrees on the point.
bool original_wall_points(const TopoDS_Face& face, const gp_Ax2& frame, const Samples& samples,
                          const Segment& rims, std::map<std::size_t, gp_Pnt>& endpoints) {
    std::array<gp_Pnt, 2> targets;
    for (int i = 0; i < 2; ++i) {
        const auto& rz = samples.rz[rims[i]];
        targets[i] = frame.Location().Translated(gp_Vec(frame.XDirection()) * rz[0] +
                                                  gp_Vec(frame.Direction()) * rz[1]);
    }
    TopTools_IndexedMapOfShape edges;
    TopExp::MapShapes(face, TopAbs_EDGE, edges);
    bool has_trim = false;
    for (int e = 1; e <= edges.Extent(); ++e) {
        BRepAdaptor_Curve curve(TopoDS::Edge(edges(e)));
        if (curve.IsClosed()) continue;
        if (curve.GetType() != GeomAbs_Line) return false;
        const gp_Pnt p = curve.Value(curve.FirstParameter()), q = curve.Value(curve.LastParameter());
        const bool start_p = targets[0].Distance(p) <= targets[0].Distance(q);
        const bool end_p = targets[1].Distance(p) <= targets[1].Distance(q);
        if (start_p == end_p) return false;
        const std::array<gp_Pnt, 2> ordered = {start_p ? p : q, end_p ? p : q};
        for (int i = 0; i < 2; ++i) {
            const auto& rz = samples.rz[rims[i]];
            const auto& point = ordered[i];
            if (distance(section_point(frame, point), rz) > LINEAR_MM) return false;
            const auto entry = endpoints.emplace(rims[i], point);
            const double ulp = std::nextafter(rz[0], std::numeric_limits<double>::infinity()) - rz[0];
            if (entry.first->second.Distance(point) > 64 * ulp) return false;
        }
        has_trim = true;
    }
    return has_trim;
}

std::vector<double> sleeve_phases(const Solid& solid, const Profile& profile, const Samples& samples,
                                  const std::vector<std::size_t>& counts, double pitch) {
    const double limit = 1e-6 * pitch;
    if (profile.seams.size() == 1) return {};
    for (const double angle : profile.seams)
        if (std::abs(std::remainder(angle, tau)) > limit) return {};

    const gp_Ax2 frame(profile.frame.Location(), profile.frame.Direction(), profile.frame.XDirection());
    TopTools_IndexedMapOfShape faces;
    TopExp::MapShapes(solid.original, TopAbs_FACE, faces);
    std::map<std::size_t, gp_Pnt> endpoints;
    std::vector<Segment> rims;
    std::size_t offset = 0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        rims.push_back({samples.segments[offset][0], samples.segments[offset + counts[i] - 1][1]});
        offset += counts[i];
        const auto& face = TopoDS::Face(faces(static_cast<int>(i + 1)));
        if (BRepAdaptor_Surface(face).GetType() != GeomAbs_Plane &&
            !original_wall_points(face, frame, samples, rims.back(), endpoints))
            return {};
    }

    std::vector<double> phases(samples.rz.size(), 0.0);
    for (const auto& [i, point] : endpoints) {
        phases[i] = azimuth(frame, spoke(frame, point));
        if (std::abs(phases[i]) > limit) return {};
    }
    offset = 0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        const auto [a, b] = rims[i];
        if (!endpoints.count(a) || !endpoints.count(b)) return {};
        for (std::size_t k = 1; k < counts[i]; ++k) {
            const auto node = samples.segments[offset + k][0];
            phases[node] = phases[a] + (phases[b] - phases[a]) * k / counts[i];
        }
        offset += counts[i];
    }
    return phases;
}

} // namespace

void revolution(std::ostream& out, const Solid& solid, const Options& o) {
    if (!std::isfinite(o.size) || o.size <= 0 || o.budget == 0)
        throw std::runtime_error("CAD size and tetrahedron budget must be positive and size must be finite");
    if (!std::isfinite(o.chord_tolerance) || o.chord_tolerance < 0)
        throw std::runtime_error("CAD chord tolerance must be positive and finite");

    const Profile section = profile(solid);
    const auto counts = sample_counts(section, o);
    if (!BRepAlgoAPI_Check(solid.shape, false, true).IsValid())
        throw std::runtime_error("Revolution requires a solid without self-intersections");
    const Samples samples = sample(section, counts);
    double outer_radius = 0;
    for (const auto& rz : samples.rz) outer_radius = std::max(outer_radius, rz[0]);
    const auto minimum_sectors = circle_sectors(outer_radius, o.chord_tolerance, o.budget);

    std::optional<std::array<double, 3>> torus;
    std::vector<double> phases;
    const auto& curve = section.generators.front().curve;
    if (section.generators.size() == 1 && curve.GetType() == GeomAbs_Circle) {
        const auto circle = curve.Circle();
        const auto center = section_point(section.frame, circle.Location());
        torus = {center[0], center[1], circle.Radius()};
    } else {
        const double pitch = std::min(o.size / outer_radius, tau / minimum_sectors);
        phases = sleeve_phases(solid, section, samples, counts, pitch);
    }

    out << "{\"origin\":";
    json(out, xyz(section.frame.Location()));
    out << ",\"axis\":";
    json(out, xyz(section.frame.Direction()));
    out << ",\"radial\":";
    json(out, xyz(section.frame.XDirection()));
    out << ",\"rz\":";
    json(out, samples.rz);
    out << ",\"segments\":";
    json(out, samples.segments);
    out << ",\"side_tags\":";
    json(out, samples.tags);
    out << ",\"seam_angles\":";
    json(out, section.seams);
    out << ",\"minimum_sectors\":";
    json(out, minimum_sectors);
    out << ",\"torus\":";
    if (torus) json(out, *torus);
    else out << "null";
    out << ",\"phases\":";
    json(out, phases);
    out << '}';
}

} // namespace meshers_cad

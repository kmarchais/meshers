// Copyright (c) 2026 Kevin Marchais
#pragma once

#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <array>
#include <cmath>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace meshers_cad {
inline constexpr double LINEAR_MM = 1e-5;
using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

struct Solid {
    TopoDS_Solid shape;
    std::vector<TopoDS_Face> faces; // Original file order, with orientation from the validated solid.
    TopoDS_Shape original;
};

struct Options {
    std::string method;
    double size, chord_tolerance, rim_growth, tip_spacing, tip_growth;
    std::size_t budget, axial_layers, order;
};

template<class T>
std::array<double, 3> xyz(const T& v) { return {v.X(), v.Y(), v.Z()}; }

template<class T>
void json(std::ostream& out, const T& v) {
    if constexpr (std::is_floating_point_v<T>) {
        if (!std::isfinite(v)) throw std::runtime_error("Nonfinite CAD coordinate");
        out << v;
    } else if constexpr (std::is_integral_v<T>) {
        out << +v;
    } else {
        out << '[';
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (i) out << ',';
            json(out, v[i]);
        }
        out << ']';
    }
}

void prism_assembly(std::ostream&, const std::vector<Solid>&, const Options&);
void prism(std::ostream&, const Solid&, const Options&);
void revolution(std::ostream&, const Solid&, const Options&);
void planar(std::ostream&, const Solid&, const Options&);
void orthogonal_assembly(std::ostream&, const std::vector<Solid>&);
} // namespace meshers_cad

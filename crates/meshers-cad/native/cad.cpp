// Copyright (c) 2026 Kevin Marchais
#include "cad.hpp"

#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRep_Tool.hxx>
#include <IGESControl_Reader.hxx>
#include <IGESData_IGESModel.hxx>
#include <STEPControl_Reader.hxx>
#include <ShapeFix_Solid.hxx>
#include <Standard_Failure.hxx>
#include <Standard_Version.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <limits>
#include <locale>
#include <mutex>
#include <sstream>

namespace meshers_cad {
namespace {

template<class Reader>
TopoDS_Shape read(const char* path) {
    Reader reader;
    if (reader.ReadFile(path) != IFSelect_RetDone)
        throw std::runtime_error(std::string("CAD I/O: OpenCASCADE could not read ") + path);
    if constexpr (std::is_same_v<Reader, STEPControl_Reader>)
        reader.SetSystemLengthUnit(1.0);
    else
        reader.IGESModel()->ChangeGlobalSection().SetCascadeUnit(1.0);
    const auto roots = reader.NbRootsForTransfer();
    if (roots == 0 || reader.TransferRoots() != roots)
        throw std::runtime_error("OpenCASCADE could not transfer all CAD roots");
    return reader.OneShape();
}

void collect_parts(const TopoDS_Shape& s, std::vector<TopoDS_Shape>& parts) {
    if (s.ShapeType() == TopAbs_COMPOUND) {
        for (TopoDS_Iterator child(s); child.More(); child.Next())
            collect_parts(child.Value(), parts);
    } else {
        parts.push_back(s);
    }
}

TopoDS_Solid sew_solid(Solid& solid, bool cavities, double& seconds) {
    BRepBuilderAPI_Sewing sew(LINEAR_MM);
    sew.Add(solid.original);
    const auto start = std::chrono::steady_clock::now();
    sew.Perform();
    seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const auto& sewn = sew.SewedShape();
    if (sewn.IsNull() || sew.NbFreeEdges() || sew.NbMultipleEdges() || sew.NbDeletedFaces())
        throw std::runtime_error("CAD faces must sew to one watertight shell without loose geometry");
    for (auto& f : solid.faces)
        f = TopoDS::Face(sew.ModifiedSubShape(f));
    if (sewn.ShapeType() == TopAbs_SHELL)
        return BRepBuilderAPI_MakeSolid(TopoDS::Shell(sewn)).Solid();
    if (!cavities)
        throw std::runtime_error("CAD faces must sew to one watertight shell without loose geometry");

    std::vector<TopoDS_Shape> shells;
    collect_parts(sewn, shells);
    BRepBuilderAPI_MakeSolid builder;
    for (const auto& shell : shells) {
        if (shell.ShapeType() != TopAbs_SHELL || !BRep_Tool::IsClosed(shell))
            throw std::runtime_error("IGES cavity faces must sew to closed shells without loose geometry");
        builder.Add(TopoDS::Shell(shell));
    }
    ShapeFix_Solid fix(builder.Solid());
    fix.FixShellMode() = 0;
    fix.Perform();
    if (fix.Shape().IsNull() || fix.Shape().ShapeType() != TopAbs_SOLID)
        throw std::runtime_error("Sewn IGES shells must enclose one solid with cavities");
    return TopoDS::Solid(fix.Shape());
}

Solid validate_solid(const TopoDS_Shape& shape, bool iges, bool cavities, double& sew_seconds) {
    Solid solid;
    solid.original = shape;
    if (solid.original.IsNull())
        throw std::runtime_error("Expected one solid");
    ShapeMap faces, oriented, shells;
    TopExp::MapShapes(solid.original, TopAbs_FACE, faces);
    for (int i = 1; i <= faces.Extent(); ++i) solid.faces.push_back(TopoDS::Face(faces(i)));

    std::vector<TopoDS_Shape> parts;
    collect_parts(solid.original, parts);
    if (parts.size() == 1 && parts.front().ShapeType() == TopAbs_SOLID)
        solid.shape = TopoDS::Solid(parts.front());
    else if (!parts.empty() && std::all_of(parts.begin(), parts.end(), [](const auto& p) {
        return p.ShapeType() == TopAbs_FACE || p.ShapeType() == TopAbs_SHELL;
    }))
        solid.shape = sew_solid(solid, cavities && iges, sew_seconds);
    else
        throw std::runtime_error("Expected one solid without loose edges, vertices, or additional bodies");

    TopExp::MapShapes(solid.shape, TopAbs_SHELL, shells);
    if (shells.IsEmpty() || (!cavities && shells.Extent() != 1) ||
        std::any_of(shells.cbegin(), shells.cend(), [](const auto& s) { return !BRep_Tool::IsClosed(s); }) ||
        !BRepLib::OrientClosedSolid(solid.shape) || !BRepCheck_Analyzer(solid.shape).IsValid())
        throw std::runtime_error(cavities ? "Expected one valid watertight solid"
                                          : "Expected one valid watertight shell without internal cavities");
    TopExp::MapShapes(solid.shape, TopAbs_FACE, oriented);
    if (oriented.Extent() != faces.Extent())
        throw std::runtime_error("Sewing changed the CAD face correspondence");
    std::vector<bool> used(oriented.Extent());
    for (auto& face : solid.faces) {
        const int i = oriented.FindIndex(face);
        if (!i || used[i-1]) throw std::runtime_error("Sewing changed the CAD face correspondence");
        used[i-1] = true;
        face = TopoDS::Face(oriented(i));
    }
    return solid;
}

char* copy(const char* src) noexcept {
    const auto length = std::strlen(src) + 1;
    auto* out = static_cast<char*>(std::malloc(length));
    if (out) std::memcpy(out, src, length);
    return out;
}
} // namespace

// C-layout arguments and an owned UTF-8 result. No C++ exception crosses this boundary.
struct Controls {
    double size, chord_tolerance, rim_growth, tip_spacing, tip_growth;
    std::size_t budget, axial_layers, order;
};

#if defined(MESHERS_CAD_SHARED) && defined(_WIN32)
#define MESHERS_CAD_API extern "C" __declspec(dllexport)
#elif defined(MESHERS_CAD_SHARED)
#define MESHERS_CAD_API extern "C" __attribute__((visibility("default")))
#else
#define MESHERS_CAD_API extern "C"
#endif

MESHERS_CAD_API int meshers_cad_read(const char* path, int iges, const char* method,
    const Controls* c, const char* /* reserved */, char** result) noexcept {
    try {
        // Serialize OCCT exchange, sewing, and BRep inspection across threads
        // because OCCT translators mutate process-wide global parameters.
        static std::mutex occt_mutex;
        std::lock_guard<std::mutex> guard(occt_mutex);
        const Options o{method,c->size,c->chord_tolerance,c->rim_growth,c->tip_spacing,
                        c->tip_growth,c->budget,c->axial_layers,c->order};
        double seconds = -1.;
        const auto shape = iges ? read<IGESControl_Reader>(path) : read<STEPControl_Reader>(path);
        std::ostringstream out;
        out.imbue(std::locale::classic());
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        out << "{\"data\":";
        if (o.method == "assembly") {
            std::vector<TopoDS_Shape> parts;
            collect_parts(shape, parts);
            if (parts.size() < 2)
                throw std::runtime_error("Expected at least two explicit solid bodies");
            std::vector<Solid> solids;
            solids.reserve(parts.size());
            for (const auto& part : parts) {
                if (part.ShapeType() != TopAbs_SOLID)
                    throw std::runtime_error("Assembly requires explicit solids without loose faces or shells");
                solids.push_back(validate_solid(part, iges != 0, true, seconds));
            }
            try {
                std::ostringstream ortho_out;
                ortho_out.imbue(std::locale::classic());
                ortho_out << std::setprecision(std::numeric_limits<double>::max_digits10);
                orthogonal_assembly(ortho_out, solids);
                out << ortho_out.str();
            } catch (const std::exception& ortho_err) {
                const std::string msg = ortho_err.what();
                if (msg == "Overlapping assembly solids" || msg.rfind("meshing failed:", 0) == 0)
                    throw;
                auto prism_opt = o;
                prism_opt.method = "prism";
                std::ostringstream prism_out;
                prism_out.imbue(std::locale::classic());
                prism_out << std::setprecision(std::numeric_limits<double>::max_digits10);
                prism_out << "{\"kind\":\"prism\",\"face_counts\":[";
                for (size_t i = 0; i < solids.size(); ++i) {
                    if (i) prism_out << ',';
                    prism_out << solids[i].faces.size();
                }
                prism_out << "],\"bodies\":[";
                try {
                    for (size_t i = 0; i < solids.size(); ++i) {
                        if (i) prism_out << ',';
                        prism(prism_out, solids[i], prism_opt);
                    }
                } catch (const std::exception& prism_err) {
                    throw std::runtime_error(
                        std::string("Unsupported multi-solid CAD assembly (orthogonal: ") + msg
                        + "; prism: " + prism_err.what() + ')');
                }
                prism_out << "]}";
                // Polygonal chords can hide a narrow overlap between curved walls.
                for (std::size_t i = 0; i < solids.size(); ++i) {
                    for (std::size_t j = 0; j < i; ++j) {
                        BRepAlgoAPI_Common common(solids[i].shape, solids[j].shape);
                        if (!common.IsDone())
                            throw std::runtime_error("Cannot verify prism assembly overlap");
                        ShapeMap volumes;
                        TopExp::MapShapes(common.Shape(), TopAbs_SOLID, volumes);
                        if (volumes.Extent() != 0)
                            throw std::runtime_error("Overlapping assembly solids");
                    }
                }
                out << prism_out.str();
            }
        } else {
            const auto s = validate_solid(shape, iges != 0, o.method == "orthogonal", seconds);
            if (o.method == "revolution") revolution(out,s,o);
            else if (o.method == "polyhedral" || o.method == "orthogonal" || o.method == "mapped" || o.method == "mapped-hex8")
                planar(out,s,o);
            else prism(out,s,o);
            if (seconds >= 0)
                out << ",\"repair\":{\"algorithm\":\"BRepBuilderAPI_Sewing\",\"tolerance_mm\":" << LINEAR_MM
                    << ",\"sew\":true,\"analyze_degenerate\":true,\"cut_free_edges\":true,\"non_manifold\":false,\"perform_seconds\":" << seconds << '}';
        }
        out << '}';
        *result = copy(out.str().c_str());
        return *result ? 0 : 1;
    } catch (const Standard_Failure& e) {
#if OCC_VERSION_HEX >= 0x080000
        const char* msg = e.what();
#else
        const char* msg = e.GetMessageString();
#endif
        *result = copy(msg ? msg : "Open CASCADE failure");
    } catch (const std::exception& e) {
        *result = copy(e.what());
    } catch (...) {
        *result = copy("Unknown Open CASCADE failure");
    }
    return 1;
}

MESHERS_CAD_API void meshers_cad_free(char* result) noexcept { std::free(result); }
} // namespace meshers_cad

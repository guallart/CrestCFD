#pragma once

#include "crest_cfd/mesh/cell.hpp"
#include "crest_cfd/mesh/face.hpp"
#include "crest_cfd/mesh/mesh.hpp"
#include "crest_cfd/core/vector.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

// ---------------------------------------------------------------------------
// Gmsh element-type codes (MSH 4.1)
// ---------------------------------------------------------------------------
//   1  → 2-node line
//   2  → 3-node triangle
//   3  → 4-node quadrangle
//   4  → 4-node tetrahedron
//   5  → 8-node hexahedron
//   6  → 6-node prism
//   7  → 5-node pyramid
//  15  → 1-node point
// ---------------------------------------------------------------------------

namespace GmshElementType {
    constexpr int Point      = 15;
    constexpr int Line2      = 1;
    constexpr int Tri3       = 2;
    constexpr int Quad4      = 3;
    constexpr int Tet4       = 4;
    constexpr int Hex8       = 5;
    constexpr int Prism6     = 6;
    constexpr int Pyramid5   = 7;
}


inline int faceElementType(size_t numVertices) {
    switch (numVertices) {
        case 3: return GmshElementType::Tri3;
        case 4: return GmshElementType::Quad4;
        default:
            throw std::runtime_error("Unsupported face vertex count: " +
                                     std::to_string(numVertices));
    }
}

inline int cellElementType(size_t numVertices) {
    switch (numVertices) {
        case 4:  return GmshElementType::Tet4;
        case 5:  return GmshElementType::Pyramid5;
        case 6:  return GmshElementType::Prism6;
        case 8:  return GmshElementType::Hex8;
        default:
            throw std::runtime_error("Unsupported cell vertex count: " +
                                     std::to_string(numVertices));
    }
}


struct BoundaryGroup {
    int      physicalTag;
    int      entityTag;
    std::string name;
};

inline std::unordered_map<FaceType, BoundaryGroup> defaultBoundaryGroups() {
    return {
        { FaceType::Bottom,   { 1, 1, "Bottom"   } },
        { FaceType::Top,      { 2, 2, "Top"      } },
        { FaceType::West,     { 3, 3, "West"     } },
        { FaceType::East,     { 4, 4, "East"     } },
        { FaceType::North,    { 5, 5, "North"    } },
        { FaceType::South,    { 6, 6, "South"    } },
        { FaceType::Interior, { 7, 7, "Interior" } },
    };
}

inline void exportToMsh(const std::string &filename, const Mesh &mesh) {
    const std::vector<Vector> &vertices = mesh.vertices;
    const std::vector<Face> &faces = mesh.faces;
    const std::vector<Cell> &cells = mesh.cells;

    std::ofstream out(filename);
    if (!out.is_open())
        throw std::runtime_error("Cannot open file for writing: " + filename);

    out << std::setprecision(15);

    const auto boundaryGroups = defaultBoundaryGroups();

    // Volume entity: tag 1, dimension 3
    constexpr int volumePhysicalTag = 10;
    constexpr int volumeEntityTag   = 1;
    const std::string volumeName    = "Fluid";

    // -----------------------------------------------------------------------
    // $MeshFormat
    // -----------------------------------------------------------------------
    out << "$MeshFormat\n";
    out << "4.1 0 8\n";   // version 4.1, ASCII (0), sizeof(size_t)=8
    out << "$EndMeshFormat\n";

    // -----------------------------------------------------------------------
    // $PhysicalNames
    // -----------------------------------------------------------------------
    // Count distinct boundary types actually present in the face list.
    std::unordered_map<FaceType, bool> usedTypes;
    for (const Face &f : faces)
        if (f.type != FaceType::Interior)
            usedTypes[f.type] = true;

    // total = boundary surface groups + 1 volume group
    int numPhysical = static_cast<int>(usedTypes.size()) + 1;
    out << "$PhysicalNames\n";
    out << numPhysical << "\n";
    // surface groups (dim 2)
    for (auto &[ftype, used] : usedTypes) {
        const auto &bg = boundaryGroups.at(ftype);
        out << "2 " << bg.physicalTag << " \"" << bg.name << "\"\n";
    }
    // volume group (dim 3)
    out << "3 " << volumePhysicalTag << " \"" << volumeName << "\"\n";
    out << "$EndPhysicalNames\n";

    // -----------------------------------------------------------------------
    // $Entities  (minimal: one volume + one surface per boundary group)
    // -----------------------------------------------------------------------
    // We need bounding boxes for the surface entities.  Compute them lazily
    // per boundary type from the vertices of the relevant faces.
    struct BBox { double xmin,ymin,zmin, xmax,ymax,zmax; };
    auto infinityBBox = []() -> BBox {
        constexpr double inf = std::numeric_limits<double>::max();
        return { inf, inf, inf, -inf, -inf, -inf };
    };
    auto expandBBox = [](BBox &bb, const Vector &v) {
        bb.xmin = std::min(bb.xmin, v.x);  bb.xmax = std::max(bb.xmax, v.x);
        bb.ymin = std::min(bb.ymin, v.y);  bb.ymax = std::max(bb.ymax, v.y);
        bb.zmin = std::min(bb.zmin, v.z);  bb.zmax = std::max(bb.zmax, v.z);
    };

    std::unordered_map<FaceType, BBox> bboxByType;
    for (auto &[ftype, _] : usedTypes)
        bboxByType[ftype] = infinityBBox();

    for (const Face &f : faces) {
        if (f.type == FaceType::Interior) continue;
        auto &bb = bboxByType[f.type];
        for (size_t vIdx : f.vertexIdx)
            expandBBox(bb, vertices[vIdx]);
    }

    // Global bounding box for the volume entity
    BBox volBBox = infinityBBox();
    for (const Vector &v : vertices)
        expandBBox(volBBox, v);

    // numPoints=0, numCurves=0, numSurfaces=usedTypes.size(), numVolumes=1
    out << "$Entities\n";
    out << "0 0 " << usedTypes.size() << " 1\n";

    // Surface entities
    for (auto &[ftype, used] : usedTypes) {
        const auto &bg = boundaryGroups.at(ftype);
        const BBox &bb = bboxByType[ftype];
        out << bg.entityTag << " "
            << bb.xmin << " " << bb.ymin << " " << bb.zmin << " "
            << bb.xmax << " " << bb.ymax << " " << bb.zmax << " "
            << "1 " << bg.physicalTag << " "  // 1 physical tag
            << "0\n";                         // 0 bounding curves
    }

    // Volume entity
    out << volumeEntityTag << " "
        << volBBox.xmin << " " << volBBox.ymin << " " << volBBox.zmin << " "
        << volBBox.xmax << " " << volBBox.ymax << " " << volBBox.zmax << " "
        << "1 " << volumePhysicalTag << " "   // 1 physical tag
        << "0\n";                             // 0 bounding surfaces (simplified)
    out << "$EndEntities\n";

    // -----------------------------------------------------------------------
    // $Nodes
    // -----------------------------------------------------------------------
    // One block, all vertices.  Node tags are 1-based (vertex index + 1).
    size_t numNodes = vertices.size();
    out << "$Nodes\n";
    // numEntityBlocks numNodes minTag maxTag
    out << "1 " << numNodes << " 1 " << numNodes << "\n";
    // entityDim=3, entityTag=volumeEntityTag, parametric=0, numNodes
    out << "3 " << volumeEntityTag << " 0 " << numNodes << "\n";

    // all tags
    for (size_t i = 0; i < numNodes; ++i)
        out << (i + 1) << "\n";

    // all coordinates
    for (size_t i = 0; i < numNodes; ++i) {
        const Vector &v = vertices[i];
        out << v.x << " " << v.y << " " << v.z << "\n";
    }
    out << "$EndNodes\n";

    // -----------------------------------------------------------------------
    // $Elements
    // -----------------------------------------------------------------------
    // We write one block per boundary face type (dim 2)
    // and one block for all normal cells (dim 3).
    //
    // Collect boundary faces grouped by FaceType.
    std::unordered_map<FaceType, std::vector<const Face *>> facesByType;
    for (const Face &f : faces) {
        if (f.type != FaceType::Interior)
            facesByType[f.type].push_back(&f);
    }

    size_t numBlocks = facesByType.size() + 1; // +1 for volume block

    // Count total elements
    size_t numFaceElems = 0;
    for (auto &[ftype, fvec] : facesByType)
        numFaceElems += fvec.size();
    size_t numCellElems = mesh.cellCount;
    size_t totalElems   = numFaceElems + numCellElems;

    // Assign contiguous element tags: faces first, then cells.
    size_t elemTag = 1;

    out << "$Elements\n";
    out << numBlocks << " " << totalElems
        << " 1 " << totalElems << "\n";

    // --- Boundary face blocks (dim 2) ---
    for (auto &[ftype, fvec] : facesByType) {
        if (fvec.empty()) continue;

        const auto &bg = boundaryGroups.at(ftype);
        int etype = faceElementType(fvec[0]->vertexIdx.size());

        out << "2 " << bg.entityTag << " " << etype
            << " " << fvec.size() << "\n";

        for (const Face *fp : fvec) {
            out << elemTag++;
            for (size_t vIdx : fp->vertexIdx)
                out << " " << (vIdx + 1); // 1-based
            out << "\n";
        }
    }

    // --- Volume cell block (dim 3) ---
    {
        // Determine element type from the first normal cell.
        // (All cells in a structured hex mesh will have the same type.)
        size_t firstVertCount = cells[0].verticesIdx.size();
        int etype = cellElementType(firstVertCount);

        out << "3 " << volumeEntityTag << " " << etype
            << " " << mesh.cellCount << "\n";

        for (size_t i = 0; i < mesh.cellCount; ++i) {
            const Cell &c = cells[i];
            out << elemTag++;
            for (size_t vIdx : c.verticesIdx)
                out << " " << (vIdx + 1); // 1-based
            out << "\n";
        }
    }

    out << "$EndElements\n";

    out.close();
}

inline void exportToMsh(const std::string            &filename,
                        const std::vector<Vector>    &vertices,
                        const std::vector<Face>      &faces,
                        const std::vector<Cell>      &cells,
                        size_t                        cellCount)
{
    std::ofstream out(filename);
    if (!out.is_open())
        throw std::runtime_error("Cannot open file for writing: " + filename);

    out << std::setprecision(15); // maximum double precision

    const auto boundaryGroups = defaultBoundaryGroups();

    // Volume entity: tag 1, dimension 3
    constexpr int volumePhysicalTag = 10;
    constexpr int volumeEntityTag   = 1;
    const std::string volumeName    = "Fluid";

    // -----------------------------------------------------------------------
    // $MeshFormat
    // -----------------------------------------------------------------------
    out << "$MeshFormat\n";
    out << "4.1 0 8\n";   // version 4.1, ASCII (0), sizeof(size_t)=8
    out << "$EndMeshFormat\n";

    // -----------------------------------------------------------------------
    // $PhysicalNames
    // -----------------------------------------------------------------------
    // Count distinct boundary types actually present in the face list.
    std::unordered_map<FaceType, bool> usedTypes;
    for (const Face &f : faces)
        if (f.type != FaceType::Interior)
            usedTypes[f.type] = true;

    // total = boundary surface groups + 1 volume group
    int numPhysical = static_cast<int>(usedTypes.size()) + 1;
    out << "$PhysicalNames\n";
    out << numPhysical << "\n";
    // surface groups (dim 2)
    for (auto &[ftype, used] : usedTypes) {
        const auto &bg = boundaryGroups.at(ftype);
        out << "2 " << bg.physicalTag << " \"" << bg.name << "\"\n";
    }
    // volume group (dim 3)
    out << "3 " << volumePhysicalTag << " \"" << volumeName << "\"\n";
    out << "$EndPhysicalNames\n";

    // -----------------------------------------------------------------------
    // $Entities  (minimal: one volume + one surface per boundary group)
    // -----------------------------------------------------------------------
    // We need bounding boxes for the surface entities.  Compute them lazily
    // per boundary type from the vertices of the relevant faces.
    struct BBox { double xmin,ymin,zmin, xmax,ymax,zmax; };
    auto infinityBBox = []() -> BBox {
        constexpr double inf = std::numeric_limits<double>::max();
        return { inf, inf, inf, -inf, -inf, -inf };
    };
    auto expandBBox = [](BBox &bb, const Vector &v) {
        bb.xmin = std::min(bb.xmin, v.x);  bb.xmax = std::max(bb.xmax, v.x);
        bb.ymin = std::min(bb.ymin, v.y);  bb.ymax = std::max(bb.ymax, v.y);
        bb.zmin = std::min(bb.zmin, v.z);  bb.zmax = std::max(bb.zmax, v.z);
    };

    std::unordered_map<FaceType, BBox> bboxByType;
    for (auto &[ftype, _] : usedTypes)
        bboxByType[ftype] = infinityBBox();

    for (const Face &f : faces) {
        if (f.type == FaceType::Interior) continue;
        auto &bb = bboxByType[f.type];
        for (size_t vIdx : f.vertexIdx)
            expandBBox(bb, vertices[vIdx]);
    }

    // Global bounding box for the volume entity
    BBox volBBox = infinityBBox();
    for (const Vector &v : vertices)
        expandBBox(volBBox, v);

    // numPoints=0, numCurves=0, numSurfaces=usedTypes.size(), numVolumes=1
    out << "$Entities\n";
    out << "0 0 " << usedTypes.size() << " 1\n";

    // Surface entities
    for (auto &[ftype, used] : usedTypes) {
        const auto &bg = boundaryGroups.at(ftype);
        const BBox &bb = bboxByType[ftype];
        out << bg.entityTag << " "
            << bb.xmin << " " << bb.ymin << " " << bb.zmin << " "
            << bb.xmax << " " << bb.ymax << " " << bb.zmax << " "
            << "1 " << bg.physicalTag << " "  // 1 physical tag
            << "0\n";                          // 0 bounding curves
    }

    // Volume entity
    out << volumeEntityTag << " "
        << volBBox.xmin << " " << volBBox.ymin << " " << volBBox.zmin << " "
        << volBBox.xmax << " " << volBBox.ymax << " " << volBBox.zmax << " "
        << "1 " << volumePhysicalTag << " "   // 1 physical tag
        << "0\n";                              // 0 bounding surfaces (simplified)
    out << "$EndEntities\n";

    // -----------------------------------------------------------------------
    // $Nodes
    // -----------------------------------------------------------------------
    // One block, all vertices.  Node tags are 1-based (vertex index + 1).
    size_t numNodes = vertices.size();
    out << "$Nodes\n";
    // numEntityBlocks numNodes minTag maxTag
    out << "1 " << numNodes << " 1 " << numNodes << "\n";
    // entityDim=3, entityTag=volumeEntityTag, parametric=0, numNodes
    out << "3 " << volumeEntityTag << " 0 " << numNodes << "\n";

    // First: all tags
    for (size_t i = 0; i < numNodes; ++i)
        out << (i + 1) << "\n";

    // Then: all coordinates
    for (size_t i = 0; i < numNodes; ++i) {
        const Vector &v = vertices[i];
        out << v.x << " " << v.y << " " << v.z << "\n";
    }
    out << "$EndNodes\n";

    // -----------------------------------------------------------------------
    // $Elements
    // -----------------------------------------------------------------------
    // We write one block per boundary face type (dim 2)
    // and one block for all normal cells (dim 3).
    //
    // Collect boundary faces grouped by FaceType.
    std::unordered_map<FaceType, std::vector<const Face *>> facesByType;
    for (const Face &f : faces) {
        if (f.type != FaceType::Interior)
            facesByType[f.type].push_back(&f);
    }

    size_t numBlocks = facesByType.size() + 1; // +1 for volume block

    // Count total elements
    size_t numFaceElems = 0;
    for (auto &[ftype, fvec] : facesByType)
        numFaceElems += fvec.size();
    size_t numCellElems = cellCount;
    size_t totalElems   = numFaceElems + numCellElems;

    // Assign contiguous element tags: faces first, then cells.
    size_t elemTag = 1;

    out << "$Elements\n";
    out << numBlocks << " " << totalElems
        << " 1 " << totalElems << "\n";

    // --- Boundary face blocks (dim 2) ---
    for (auto &[ftype, fvec] : facesByType) {
        if (fvec.empty()) continue;

        const auto &bg = boundaryGroups.at(ftype);
        int etype = faceElementType(fvec[0]->vertexIdx.size());

        out << "2 " << bg.entityTag << " " << etype
            << " " << fvec.size() << "\n";

        for (const Face *fp : fvec) {
            out << elemTag++;
            for (size_t vIdx : fp->vertexIdx)
                out << " " << (vIdx + 1); // 1-based
            out << "\n";
        }
    }

    // --- Volume cell block (dim 3) ---
    {
        // Determine element type from the first normal cell.
        // (All cells in a structured hex mesh will have the same type.)
        size_t firstVertCount = cells[0].verticesIdx.size();
        int etype = cellElementType(firstVertCount);

        out << "3 " << volumeEntityTag << " " << etype
            << " " << cellCount << "\n";

        for (size_t i = 0; i < cellCount; ++i) {
            const Cell &c = cells[i];
            out << elemTag++;
            for (size_t vIdx : c.verticesIdx)
                out << " " << (vIdx + 1); // 1-based
            out << "\n";
        }
    }

    out << "$EndElements\n";

    out.close();
}

// ---------------------------------------------------------------------------
// importFromMsh
// ---------------------------------------------------------------------------
// Reads a Gmsh MSH 4.1 ASCII file and populates a Mesh.
//
// Steps performed:
//   1. Read $Nodes       → mesh.vertices  (0-based ids)
//   2. Read $Elements    → dim-2 elements become Face objects (with FaceType
//                          inferred from the physical name in $PhysicalNames)
//                          dim-3 elements become normal Cell objects
//   3. Build interior faces by iterating cell–cell shared face sets
//   4. Call Cell::build() on every normal cell
//   5. Create ghost cells via Cell::Ghost() for every boundary face
//
// Assumptions / limitations:
//   - ASCII mode only (binary not supported here)
//   - Only the sections $MeshFormat, $PhysicalNames, $Nodes, $Elements
//     are parsed; all other sections are skipped.
//   - The physical name strings must match those written by exportToMsh
//     (case-sensitive: "Bottom", "Top", "West", "East", "North", "South",
//      "Interior", "Fluid").
// ---------------------------------------------------------------------------

// Helper: map physical name string → FaceType
inline FaceType faceTypeFromName(const std::string &name) {
    if (name == "Bottom")   return FaceType::Bottom;
    if (name == "Top")      return FaceType::Top;
    if (name == "West")     return FaceType::West;
    if (name == "East")     return FaceType::East;
    if (name == "North")    return FaceType::North;
    if (name == "South")    return FaceType::South;
    return FaceType::Interior; // "Interior" or anything unrecognised
}

// Helper: number of nodes expected for each Gmsh element type
inline int nodesForElementType(int etype) {
    switch (etype) {
        case GmshElementType::Tri3:     return 3;
        case GmshElementType::Quad4:    return 4;
        case GmshElementType::Tet4:     return 4;
        case GmshElementType::Pyramid5: return 5;
        case GmshElementType::Prism6:   return 6;
        case GmshElementType::Hex8:     return 8;
        case GmshElementType::Point:    return 1;
        case GmshElementType::Line2:    return 2;
        default: return -1; // unknown / unsupported
    }
}

inline bool seekSection(std::ifstream &in, const std::string &header) {
    std::string line;
    while (std::getline(in, line)) {
        if (line == header) return true;
    }
    return false;
}

inline Mesh importFromMsh(const std::string &filename) {
    std::ifstream in(filename);
    if (!in.is_open())
        throw std::runtime_error("Cannot open file for reading: " + filename);

    Mesh mesh;

    // -----------------------------------------------------------------------
    // Pass 1 – $PhysicalNames
    // Map physicalTag(int) → FaceType (for dim-2) or "volume" (for dim-3)
    // -----------------------------------------------------------------------
    std::unordered_map<int, FaceType> physTagToFaceType; // dim-2 surface tags
    std::unordered_set<int>           volumePhysTags;    // dim-3 volume tags

    in.clear();
    in.seekg(0);
    if (seekSection(in, "$PhysicalNames")) {
        int numPhysical = 0;
        in >> numPhysical;
        in.ignore();
        for (int i = 0; i < numPhysical; ++i) {
            int dim, tag;
            std::string name;
            in >> dim >> tag;
            in.ignore(); // skip space before quoted name
            std::getline(in, name);
            // Strip surrounding quotes
            if (!name.empty() && name.front() == '"') name = name.substr(1);
            if (!name.empty() && name.back()  == '"') name.pop_back();

            if (dim == 2)
                physTagToFaceType[tag] = faceTypeFromName(name);
            else if (dim == 3)
                volumePhysTags.insert(tag);
        }
    }

    // -----------------------------------------------------------------------
    // Pass 2 – $Entities  (only to map entityTag → physicalTag for dim-2/3)
    // We need this to know, for each element block, what FaceType to assign.
    // -----------------------------------------------------------------------
    // Maps: surfaceEntityTag → FaceType
    //       volumeEntityTag  → "volume" (bool)
    std::unordered_map<int, FaceType> surfEntityToFaceType;
    std::unordered_set<int>           volumeEntityTags;

    in.clear();
    in.seekg(0);
    if (seekSection(in, "$Entities")) {
        size_t nPoints, nCurves, nSurfaces, nVolumes;
        in >> nPoints >> nCurves >> nSurfaces >> nVolumes;

        // Skip point entities
        for (size_t i = 0; i < nPoints; ++i) {
            int tag; double x, y, z; size_t nPhys;
            in >> tag >> x >> y >> z >> nPhys;
            for (size_t j = 0; j < nPhys; ++j) { int pt; in >> pt; }
        }
        // Skip curve entities
        for (size_t i = 0; i < nCurves; ++i) {
            int tag; double x0,y0,z0,x1,y1,z1; size_t nPhys;
            in >> tag >> x0 >> y0 >> z0 >> x1 >> y1 >> z1 >> nPhys;
            for (size_t j = 0; j < nPhys; ++j) { int pt; in >> pt; }
            size_t nBound; in >> nBound;
            for (size_t j = 0; j < nBound; ++j) { int pt; in >> pt; }
        }
        // Read surface entities → map to FaceType
        for (size_t i = 0; i < nSurfaces; ++i) {
            int tag; double x0,y0,z0,x1,y1,z1; size_t nPhys;
            in >> tag >> x0 >> y0 >> z0 >> x1 >> y1 >> z1 >> nPhys;
            FaceType ft = FaceType::Interior;
            for (size_t j = 0; j < nPhys; ++j) {
                int physTag; in >> physTag;
                if (physTagToFaceType.count(physTag))
                    ft = physTagToFaceType[physTag];
            }
            surfEntityToFaceType[tag] = ft;
            size_t nBound; in >> nBound;
            for (size_t j = 0; j < nBound; ++j) { int pt; in >> pt; }
        }
        // Read volume entities
        for (size_t i = 0; i < nVolumes; ++i) {
            int tag; double x0,y0,z0,x1,y1,z1; size_t nPhys;
            in >> tag >> x0 >> y0 >> z0 >> x1 >> y1 >> z1 >> nPhys;
            for (size_t j = 0; j < nPhys; ++j) { int pt; in >> pt; }
            volumeEntityTags.insert(tag);
            size_t nBound; in >> nBound;
            for (size_t j = 0; j < nBound; ++j) { int pt; in >> pt; }
        }
    }

    // -----------------------------------------------------------------------
    // Pass 3 – $Nodes
    // -----------------------------------------------------------------------
    in.clear();
    in.seekg(0);
    if (!seekSection(in, "$Nodes"))
        throw std::runtime_error("$Nodes section not found in " + filename);

    size_t numEntityBlocks, numNodes, minTag, maxTag;
    in >> numEntityBlocks >> numNodes >> minTag >> maxTag;

    // nodeTag (1-based) → 0-based index in mesh.vertices
    std::unordered_map<size_t, size_t> nodeTagToIdx;
    nodeTagToIdx.reserve(numNodes);
    mesh.vertices.reserve(numNodes);

    for (size_t b = 0; b < numEntityBlocks; ++b) {
        int entityDim, entityTag, parametric;
        size_t numNodesInBlock;
        in >> entityDim >> entityTag >> parametric >> numNodesInBlock;

        std::vector<size_t> tags(numNodesInBlock);
        for (size_t i = 0; i < numNodesInBlock; ++i)
            in >> tags[i];

        for (size_t i = 0; i < numNodesInBlock; ++i) {
            double x, y, z;
            in >> x >> y >> z;
            // Ignore parametric coordinates if present
            if (parametric) {
                if (entityDim >= 1) { double u; in >> u; }
                if (entityDim >= 2) { double v; in >> v; }
                if (entityDim == 3) { double w; in >> w; }
            }
            size_t idx = mesh.vertices.size();
            mesh.vertices.emplace_back(x, y, z, idx);
            nodeTagToIdx[tags[i]] = idx;
        }
    }

    // -----------------------------------------------------------------------
    // Pass 4 – $Elements
    // -----------------------------------------------------------------------
    in.clear();
    in.seekg(0);
    if (!seekSection(in, "$Elements"))
        throw std::runtime_error("$Elements section not found in " + filename);

    size_t numElemBlocks, numElements, minElemTag, maxElemTag;
    in >> numElemBlocks >> numElements >> minElemTag >> maxElemTag;

    // Temporary storage: boundary faces read from the file (dim-2 elements).
    // We store them with their FaceType before deduplication against the
    // faces we will derive from cells.
    struct RawFace {
        std::vector<size_t> vertIdx; // 0-based vertex indices
        FaceType            type;
    };
    std::vector<RawFace> rawBoundaryFaces;

    // Temporary cell vertex lists (dim-3 elements)
    struct RawCell {
        std::vector<size_t> vertIdx; // 0-based
    };
    std::vector<RawCell> rawCells;

    for (size_t b = 0; b < numElemBlocks; ++b) {
        int entityDim, entityTag, elementType;
        size_t numElemsInBlock;
        in >> entityDim >> entityTag >> elementType >> numElemsInBlock;

        int nNodes = nodesForElementType(elementType);
        if (nNodes < 0) {
            // Unknown type – skip the block
            for (size_t i = 0; i < numElemsInBlock; ++i) {
                std::string line;
                std::getline(in >> std::ws, line); // consume the line
            }
            continue;
        }

        for (size_t i = 0; i < numElemsInBlock; ++i) {
            size_t elemTag;
            in >> elemTag;
            std::vector<size_t> nodeIdxs(nNodes);
            for (int j = 0; j < nNodes; ++j) {
                size_t nodeTag; in >> nodeTag;
                nodeIdxs[j] = nodeTagToIdx.at(nodeTag);
            }

            if (entityDim == 2) {
                FaceType ft = FaceType::Interior;
                if (surfEntityToFaceType.count(entityTag))
                    ft = surfEntityToFaceType[entityTag];
                rawBoundaryFaces.push_back({ nodeIdxs, ft });
            } else if (entityDim == 3) {
                rawCells.push_back({ nodeIdxs });
            }
            // dim-0 and dim-1 elements are ignored
        }
    }

    // -----------------------------------------------------------------------
    // Step 5 – Build normal cells and all faces
    // -----------------------------------------------------------------------
    // We will build Face objects from the cell vertex lists, deduplicate them
    // (shared interior faces appear in two cells), then assign FaceType from
    // the rawBoundaryFaces we read.
    //
    // Face deduplication key: sorted vertex index set.
    // -----------------------------------------------------------------------

    // sorted-vertex-set → index in mesh.faces
    auto makeFaceKey = [](const std::vector<size_t> &verts) {
        std::vector<size_t> s = verts;
        std::sort(s.begin(), s.end());
        // Pack into a string for use as hash key
        std::string key;
        key.reserve(s.size() * sizeof(size_t));
        for (size_t v : s) {
            const char *p = reinterpret_cast<const char *>(&v);
            key.append(p, sizeof(size_t));
        }
        return key;
    };

    std::unordered_map<std::string, size_t> faceKeyToIdx;

    // Build normal cells
    mesh.cells.reserve(rawCells.size());
    for (size_t ci = 0; ci < rawCells.size(); ++ci) {
        Cell cell;
        cell.id          = ci;
        cell.type        = CellType::Normal;
        cell.verticesIdx = rawCells[ci].vertIdx;

        // Generate all faces of this cell from its vertices.
        // For a hexahedron (8 nodes) the 6 faces are quads.
        // For a tetrahedron (4 nodes) the 4 faces are triangles.
        // We enumerate faces using the standard Gmsh node ordering.
        std::vector<std::vector<size_t>> cellFaceVerts;
        const auto &v = cell.verticesIdx;
        switch (v.size()) {
            case 4: // Tet4: faces are triangles
                cellFaceVerts = {
                    {v[0],v[1],v[2]}, {v[0],v[1],v[3]},
                    {v[1],v[2],v[3]}, {v[0],v[2],v[3]}
                };
                break;
            case 5: // Pyramid5
                cellFaceVerts = {
                    {v[0],v[1],v[2],v[3]},  // quad base
                    {v[0],v[1],v[4]}, {v[1],v[2],v[4]},
                    {v[2],v[3],v[4]}, {v[3],v[0],v[4]}
                };
                break;
            case 6: // Prism6
                cellFaceVerts = {
                    {v[0],v[1],v[2]}, {v[3],v[4],v[5]},      // tri caps
                    {v[0],v[1],v[4],v[3]}, {v[1],v[2],v[5],v[4]},
                    {v[2],v[0],v[3],v[5]}
                };
                break;
            case 8: // Hex8 – Gmsh ordering: 0-3 bottom, 4-7 top
                cellFaceVerts = {
                    {v[0],v[1],v[2],v[3]}, // bottom
                    {v[4],v[5],v[6],v[7]}, // top
                    {v[0],v[1],v[5],v[4]}, // front
                    {v[2],v[3],v[7],v[6]}, // back
                    {v[0],v[3],v[7],v[4]}, // left
                    {v[1],v[2],v[6],v[5]}  // right
                };
                break;
            default:
                throw std::runtime_error("Unsupported cell vertex count during import");
        }

        for (auto &fv : cellFaceVerts) {
            std::string key = makeFaceKey(fv);
            auto it = faceKeyToIdx.find(key);
            if (it == faceKeyToIdx.end()) {
                // New face – create it
                size_t faceIdx = mesh.faces.size();
                faceKeyToIdx[key] = faceIdx;

                Face face = [&]() -> Face {
                    if (fv.size() == 3)
                        return Face(mesh.vertices[fv[0]],
                                    mesh.vertices[fv[1]],
                                    mesh.vertices[fv[2]]);
                    else
                        return Face(mesh.vertices[fv[0]],
                                    mesh.vertices[fv[1]],
                                    mesh.vertices[fv[2]],
                                    mesh.vertices[fv[3]]);
                }();
                face.setId(faceIdx);
                face.cellL = ci;
                face.cellR = ID_NONE;
                face.vertexIdx = fv;
                mesh.faces.push_back(std::move(face));

                cell.facesIdx.push_back(faceIdx);
            } else {
                // Existing face – this cell is the right neighbour
                size_t faceIdx = it->second;
                mesh.faces[faceIdx].cellR = ci;
                cell.facesIdx.push_back(faceIdx);
            }
        }

        mesh.cells.push_back(std::move(cell));
    }
    mesh.cellCount = rawCells.size();

    // -----------------------------------------------------------------------
    // Step 6 – Assign FaceType to boundary faces
    // Match each rawBoundaryFace to the corresponding face in mesh.faces.
    // -----------------------------------------------------------------------
    for (const RawFace &rf : rawBoundaryFaces) {
        std::string key = makeFaceKey(rf.vertIdx);
        auto it = faceKeyToIdx.find(key);
        if (it != faceKeyToIdx.end())
            mesh.faces[it->second].type = rf.type;
    }

    // -----------------------------------------------------------------------
    // Step 7 – Call Cell::build() on all normal cells
    // -----------------------------------------------------------------------
    for (size_t i = 0; i < mesh.cellCount; ++i)
        mesh.cells[i].build(mesh.vertices, mesh.faces);

    // -----------------------------------------------------------------------
    // Step 8 – Create ghost cells for every boundary face
    // -----------------------------------------------------------------------
    for (size_t fi = 0; fi < mesh.faces.size(); ++fi) {
        Face &face = mesh.faces[fi];
        if (face.type == FaceType::Interior) continue;

        // The interior neighbour is whichever side is not ID_NONE
        // (after step 5, boundary faces have cellR == ID_NONE)
        size_t innerIdx = (face.cellR == ID_NONE) ? face.cellL : face.cellR;
        if (innerIdx == ID_NONE) continue; // degenerate – skip

        const Cell &innerCell = mesh.cells[innerIdx];
        size_t ghostId        = mesh.cells.size();
        Cell ghost            = Cell::Ghost(ghostId, innerCell, face);
        mesh.cells.push_back(std::move(ghost));
    }

    return mesh;
}
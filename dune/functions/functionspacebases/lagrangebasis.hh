// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#ifndef DUNE_FUNCTIONS_FUNCTIONSPACEBASES_LAGRANGEBASIS_HH
#define DUNE_FUNCTIONS_FUNCTIONSPACEBASES_LAGRANGEBASIS_HH

#include <array>
#include <bitset>
#include <cstdint>
#include <tuple>
#include <type_traits>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/typelist.hh>
#include <dune/common/indices.hh>
#include <dune/common/math.hh>
#include <dune/common/rangeutilities.hh>
#include <dune/common/std/mdarray.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/localkey.hh>
#include <dune/localfunctions/lagrange/lagrangecube.hh>
#include <dune/localfunctions/lagrange/lagrangeprism.hh>
#include <dune/localfunctions/lagrange/lagrangepyramid.hh>
#include <dune/localfunctions/lagrange/lagrangesimplex.hh>
#include <dune/localfunctions/lagrange/lagrangelfecache.hh>

#include <dune/grid/common/capabilities.hh>
#include <dune/grid/common/mcmgmapper.hh>

#include <dune/functions/functionspacebases/nodes.hh>
#include <dune/functions/functionspacebases/defaultglobalbasis.hh>
#include <dune/functions/functionspacebases/leafprebasismixin.hh>

#include <dune/grid/common/capabilities.hh>

namespace Dune {
namespace Functions {



namespace Experimental {

/**
 * \brief A class encoding the orientation of the subentities of an entity
 *
 * The FaceOrientations class provides the orientation of all faces
 * of a grid element in 2d and 3d relative to their canonical orientation
 * provided by the respective \ref ReferenceElement.
 *
 * Since 0d-faces (a.k.a. vertices) only have a single orientation this is only
 * relevant for 1d-faces (edges) and 2d faces (triangles and quadrilaterals).
 * Notice that the orientations of a face are the automorphisms of the respective
 * edge graph. I.e. the orientations of an edge are elements from the
 * [symmetric group](https://en.wikipedia.org/wiki/Symmetric_group)
 * \f$S_2\f$ while the orientations of triangles and quadrilaterals are
 * elements from the [dihedral groups](https://en.wikipedia.org/wiki/Dihedral_group)
 * \f$D_3\f$ and \f$D_4\f$, respectively.
 * The internal encoding of a face orientation describes how its _global orientation_
 * can be mapped to its _local orientation_. These two orientations are defined as follows:
 *
 * * The \ref ReferenceElement of a grid element provides a _canonical local orientation_
 *   for each face which is induced by the order of the face vertices in the \ref ReferenceElement.
 *   This orientation associates zero-based consecutive local indices to the vertices of
 *   a face. Since the local orientation depends on the mapping of the element to the
 *   \ref ReferenceElement, the same face may have different local orientations when viewed
 *   from different adjacent grid elements.
 *
 * * Given a set of globally unique vertex indices or ids, we can also associate a
 *   _unique global orientation_ to each face as follows: We first select the face
 *   vertex with the smallest global id and denote it by \f$P_0\f$. Among its neighboring
 *   vertices within the face (one for an edge, two for a 2d-face) we again select
 *   the one with the smallest global id and denote it by \f$P_1\f$. Then there is a unique
 *   automorphisms of the face that maps the edge \f$(P_0,P_1)\f$ to the edge with local
 *   vertex indices 0 and 1 in the \ref ReferenceElement.
 *   We identify this automorphism with the face orientation.
 *
 * **Binary encoding of all face orientations**
 *
 * The FaceOrientations class now encodes these automorphisms for all
 * faces of the element in binary form. Since we have \f$|S_2|=2\f$ we can
 * store the edge orientation of each edge in a single bit, while we need
 * three bits to identify one of the \f$|D_3|=6\f$ or \f$|D_4|=8\f$ orientations
 * of a 2d-face. To furthermore distinguish between triangle orientations
 * from \f$D_3\f$ and quadrilateral orientations from \f$D_4\f$ we use another
 * bit indicating if the respective face is a triangle or quadrilateral.
 * Since we have at most 12 edges and 6 2d-faces for elements up to dimension 3
 * we can use a bitfield with 36 bits as underlying storage.
 * The 12 lowest order bits encode the 1d-face orientations. These are followed
 * by 6 blocks of 4 bits for the 2d-faces.
 *
 * * For a 1d-face (edge) the bit is unset if local and global
 *   orientation coincide and set if the edge needs to be flipped.
 * * For a 2d-face (triangle or quadrilateral) the global orientation
 *   can be mapped to the local one by first rotating the vertices
 *   counter-clockwise and then reflecting the face across the
 *   xy-diagonal. The two lowest order bits store the number
 *   of counter clockwise rotations and the third is set if a subsequent
 *   reflection is required. This encoding makes use of the fact
 *   that a generator for the groups \f$D_3\f$ and \f$D_4\f$ is given by
 *   \f$\{r,s\}\f$ where \f$r\f$ is an elementary rotation and \f$s\f$ a reflection.
 *   In the binary representation of the automorphisms \f$a=s^j r^i\f$
 *   the first two bits encode the exponent \f$i\f$ and the third
 *   one the exponent \f$j\f$.
 *   The fourth bit is unset for a triangle and set for a quadrilateral.
 *   Interpreting the bits from right to left we get:
 *   \f\[
 *      (\underbrace{b_4}_{\text{is quadrilateral}}, \underbrace{b_3}_{j = b_3},\underbrace{b_2,b_1}_{i = 2 b_2 + b_1})
 *   \f\]
 *
 * The 1 or 4 bits stored for each 1d- or 2d-face can be interpreted as
 * an index from 0,1 or 0,...,15, respectively.
 * This index identifies the orientation of the corresponding face and
 * is unique when viewing the face from different elements. It can e.g.
 * be used for a table lookup of the face DOF permutation required to
 * uniquely identify face DOFs for higher order Lagrange elements.
 *
 * **Example**
 *
 * An example for a quadrilateral face is given in the following picture with local orientation
 * according to the \ref ReferenceElement on the left and global orientation
 * given global vertex ids on the right. The red primary vertex and edge
 * are determined by the vertex with smallest id (here 0) and its neighbor with
 * smallest id (here 2). To map the global orientation to the local orientation
 * of this quadrilateral (bit-encoding `1000`) we need one (bit-encoding `0001`)
 * counter-clockwise rotation to move the primary vertex to the lower left
 * and one (bit-encoding `0100`) reflection to properly orient the primary edge.
 * Hence this quadrilateral corresponds to the automorphisms \f$s^1 r^1\f$
 * with bit-encoding `1101` and face orientation index 13.
 *
 * @image html "face-orientations.svg" "Global orientation of a quadrilateral face"
 *
 * **Orientation tables**
 *
 * The following tables depict all possible face orientations for triangle or
 * quadrilateral 2d-faces. Vertices and edges of the face are both enumerated
 * according to the \ref ReferenceElement.
 * The global vertex ids are for simplicity denoted as 0,1,2,3 while any selection
 * of pairwise different less-than comparable ids can be used.
 * The primary edge is the one that induces the global orientations, i.e., connecting
 * the vertex with smallest id to its neighbors with smallest id. The edge orientations
 * in the table indicate if the (globally oriented) edge of the face is flipped
 * with respect to the \ref ReferenceElement.
 *
 * **Triangle orientations**
 *
 * | Global vertex ids | edge orientations | primary edge | rotations | reflection | automorphism            | is quadrilateral | bit-encoding | index |
 * |-------------------|-------------------|--------------|-----------|------------|-------------------------|------------------|--------------|-------|
 * | 0,1,2             | 0,0,0             | 0->1         | 0         | no         | \f$s^0 r^0\f$           | no               | 0000         | 0     |
 * | 1,2,0             | 0,1,1             | 2->0         | 1         | no         | \f$s^0 r^1\f$           | no               | 0001         | 1     |
 * | 2,0,1             | 1,1,0             | 1->2         | 2         | no         | \f$s^0 r^2\f$           | no               | 0010         | 2     |
 * | unused            |                   |              | 3         | no         | \f$s^0 r^3 = s^0 r^0\f$ | no               | 0011         | 3     |
 * | 0,2,1             | 0,0,1             | 0->2         | 0         | yes        | \f$s^1 r^0\f$           | no               | 0100         | 4     |
 * | 2,1,0             | 1,1,1             | 2->1         | 1         | yes        | \f$s^1 r^1\f$           | no               | 0101         | 5     |
 * | 1,0,2             | 1,0,0             | 1->0         | 2         | yes        | \f$s^1 r^2\f$           | no               | 0110         | 6     |
 * | unused            |                   |              | 3         | yes        | \f$s^1 r^3 = s^1 r^0\f$ | no               | 0111         | 7     |
 *
 * @note
 * Using 4 bits is redundant for a triangle since only 0,1, or 2 rotations
 * are relevant leading to the unused indices 3 and 7. Similarly only six combinations
 * of edge orientations are possible for triangle
 *
 * **Quadrilateral orientations**
 *
 * | Global vertex ids | edge orientations | primary edge | rotations | reflection | automorphism  | is quadrilateral | bit-encoding | index |
 * |-------------------|-------------------|--------------|-----------|------------|---------------|------------------|--------------|-------|
 * | 0,1,2,3           | 0,0,0,0           | 0->1         | 0         | no         | \f$s^0 r^0\f$ | yes              | 1000         | 8     |
 * | 0,1,3,2           | 0,0,0,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 0,2,3,1           | 0,1,0,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 1,2,0,3           | 1,0,0,0           | 2->0         | 1         | no         | \f$s^0 r^1\f$ | yes              | 1001         | 9     |
 * | 1,3,0,2           | 1,1,0,0           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 2,1,0,3           | 1,0,1,0           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 2,3,1,0           | 1,1,0,1           | 3->2         | 2         | no         | \f$s^0 r^2\f$ | yes              | 1010         | 10    |
 * | 3,2,1,0           | 1,1,1,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 1,3,2,0           | 0,1,0,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 2,0,3,1           | 0,0,1,1           | 1->3         | 3         | no         | \f$s^0 r^3\f$ | yes              | 1011         | 11    |
 * | 3,0,2,1           | 1,0,1,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 3,0,1,2           | 1,0,1,0           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 0,2,1,3           | 0,0,0,0           | 0->2         | 0         | yes        | \f$s^1 r^0\f$ | yes              | 1100         | 12    |
 * | 0,3,1,2           | 0,1,0,0           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 0,3,2,1           | 0,1,0,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 2,3,0,1           | 1,1,0,0           | 2->3         | 1         | yes        | \f$s^1 r^1\f$ | yes              | 1101         | 13    |
 * | 3,2,0,1           | 1,1,1,0           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 3,1,0,2           | 1,0,1,0           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 2,1,3,0           | 0,1,1,1           | 3->1         | 2         | yes        | \f$s^1 r^2\f$ | yes              | 1110         | 14    |
 * | 3,1,2,0           | 1,1,1,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 1,2,3,0           | 0,1,0,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 1,0,2,3           | 0,0,1,0           | 1->0         | 3         | yes        | \f$s^1 r^3\f$ | yes              | 1111         | 15    |
 * | 1,0,3,2           | 0,0,1,1           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 * | 2,0,1,3           | 1,0,1,0           | ^            | ^         | ^          | ^             | ^                | ^            | ^     |
 *
 * @note
 * There are always three possible permutations of vertex ids for a
 * quadrilateral that lead to the same primary edge and thus the same orientation.
 * This corresponds to the fact that the dihedral group \f$D_4\f$ of quadrilateral
 * automorphisms is a subgroup of the symmetric group \f$S_4\f$ of all vertex permutations.
 * Furthermore for a quadrilateral the face orientation
 * cannot be deduced from the edge orientations alone.
 *
 * **Complexity**
 *
 * The constructor of \ref FaceOrientations computes the orientations of all faces
 * from comparisons of pairs of vertex ids (or indices). To optimize the performance
 * the results of these comparisons are used to lookup the face orientations in
 * compile time tables. To this end vertex-id comparisons are done for each edge
 * of the element and for each diagonal of the quadrilateral faces.
 *
 * The number of resulting id comparisons is in general suboptimal, since the full
 * orientations information could be deduced from an optimal sorting network which
 * requires fewer comparisons. However, reducing the number of comparisons requires
 * to do branching depending on previous comparison results. In contrast, the
 * algorithm used here is branch-less and fully-unrollable at compile time which
 * leads to measurably faster code even in case of large id types (e.g. the `GlobalId`
 * type of `ALUGrid<...>`).
 *
 * The following table lists the number of comparisons used
 * in \ref FaceOrientations in contrast to the number in an
 * [optimal sorting network](https://en.wikipedia.org/wiki/Sorting_network) of appropriate size.
 *
 * | GeometryType  | number of vertices | index comparisons | optimal sorting network |
 * |---------------|--------------------|-------------------|-------------------------|
 * | line          | 2                  | 0                 | 1                       |
 * | triangle      | 3                  | 3                 | 3                       |
 * | quadrilateral | 4                  | 4                 | 5                       |
 * | tetrahedron   | 4                  | 6                 | 5                       |
 * | pyramid       | 5                  | 10                | 9                       |
 * | prism         | 6                  | 15                | 12                      |
 * | hexahedron    | 8                  | 24                | 19                      |
 *
 */
template<std::size_t dim>
class FaceOrientations
{
  static constexpr std::size_t maxEdges = 12;
  static constexpr std::size_t maxFacets = 6;
  static constexpr std::size_t bitsPerFacet = 4;

  using Data = std::bitset<maxEdges + maxFacets*bitsPerFacet>;

  static constexpr Data singleFacetMask = (1<<bitsPerFacet) - 1;

  //! Compute offset to 2d facet in internal binary representation
  static constexpr auto facetBitOffset(int subEntity)
  {
    return maxEdges + bitsPerFacet*subEntity;
  }

  /**
   * \brief Internal utility to compare ids from range
   *
   * \param ids A range of less-than comparable ids
   * \param c A range of size-2 ranges of indices into \p ids
   *
   * Given a range \p ids of ids and a range of index pairs \p c, this
   * checks for each pair (`c[k][0]`,`c[k][1]`) of indices if the condition
   * `ids[c[k][1]] < ids[c[k][0]]` holds true and returns the result of
   * all comparisons binary encoded as the lowest order bits of a uint32_t.
   */
  template<class I, std::size_t n>
  static constexpr auto compare(const auto& ids, const std::array<std::array<I, 2>, n>& c)
  {
    static_assert(n<=32);
    return Dune::unpackIntegerSequence([&](auto... k) {
      return ( (uint32_t(ids[c[k][1]] < ids[c[k][0]]) << k) | ... | uint8_t(0) );
    }, std::make_index_sequence<n>{});
  }

  /**
   * \brief Internal utility to compute a face orientation index
   *
   * \param elementPattern A bit pattern encoding the comparison results for the whole element
   * \param faceComparisons An array of indices to the comparisons needed to deduce the face orientation
   * \param lookUpTable A table of face orientation indices indexed by the face comparisons result
   */
  template<class I, std::size_t n>
  static constexpr uint8_t computeFaceOrientationIndex(const auto& elementPattern, const std::array<I, n>& faceComparisons, const auto& lookUpTable)
  {
    auto facePattern = Dune::unpackIntegerSequence([&](auto... k) {
      return ( (uint8_t((elementPattern >> faceComparisons[k]) & 1u) << k) | ... | uint8_t(0));
    }, std::make_index_sequence<n>{});
    return lookUpTable[facePattern];
  }

  // The TriangleFaceInfo and QuadrilateralFaceInfo structs encode a 2d face
  // of respective type within a 3d element.
  // The faceComparisons data member is a list of indices to
  // the vertex comparisons needed to deduce face orientation.
  // The indices are with respect to the full element comparison
  // list.
  // A generator for the lookup tables can be found in the faceorientationtest.cc.

  struct TriangleFaceInfo
  {
    constexpr auto orientationIndex(auto elementPattern) const
    {
      constexpr auto lookUpTable = std::array<uint8_t, 8>{
         0, 6, 0, 2, 4, 0, 1, 5
      };
      return computeFaceOrientationIndex(elementPattern, faceComparisons, lookUpTable);
    }
    std::array<uint8_t, 3> faceComparisons;
  };

  struct QuadrilateralFaceInfo
  {
    constexpr auto orientationIndex(auto elementPattern) const
    {
      constexpr auto lookUpTable = std::array<uint8_t, 64>{
         0,  0,  0, 13,  0, 13,  0, 13,
         0,  0, 10, 10,  0,  0,  0, 10,
         0,  0,  0,  0,  0, 11,  0,  0,
         0,  0, 14,  0, 11, 11, 14, 14,
        12,  9, 12,  9,  0,  9,  0,  0,
         0,  0, 12,  0,  0,  0,  0,  0,
         8,  0,  0,  0, 15, 15,  0,  0,
         8,  0,  8,  0, 15,  0,  0,  0
      };
      return computeFaceOrientationIndex(elementPattern, faceComparisons, lookUpTable);
    }
    std::array<uint8_t, 6> faceComparisons;
  };

  // For each geometry type the respective *Info struct statically stores
  // the list of edges and for 3d geometry types additionally the list of
  // face diagonals. Each edge or diagonal is stored as vertex index pair.
  // Additionally this stores (Triangle|Quadrilateral)FaceInfo objects
  // for each 2d face that encode the edges and diagonals of these faces.
  // All information could also be obtained from the reference elements.
  // But having this as constexpr arrays allows for a branch-less implementation
  // to compute the face orientations that can be fully unrolled at compile time.

  struct TriangleInfo {
    static constexpr auto edges = std::array<std::array<uint8_t, 2>, 3>{{
      { 0, 1 }, { 0, 2 }, { 1, 2 }
    }};
  };

  struct QuadrilateralInfo {
    static constexpr auto edges = std::array<std::array<uint8_t, 2>, 4>{{
      { 0, 2 }, { 1, 3 }, { 0, 1 }, { 2, 3 }
    }};
  };

  struct TetrahedronInfo {
    static constexpr auto edges = std::array<std::array<uint8_t, 2>, 6>{{
      { 0, 1 }, { 0, 2 }, { 1, 2 }, { 0, 3 }, { 1, 3 }, { 2, 3 }
    }};
    static constexpr auto diagonals = std::array<std::array<uint8_t, 2>, 0>{};
    static constexpr auto faces = std::array<TriangleFaceInfo, 4>{{
      TriangleFaceInfo{{ 0, 1, 2 }},
      TriangleFaceInfo{{ 0, 3, 4 }},
      TriangleFaceInfo{{ 1, 3, 5 }},
      TriangleFaceInfo{{ 2, 4, 5 }}
    }};
  };

  struct HexahedronInfo {
    static constexpr auto edges = std::array<std::array<uint8_t, 2>, 12>{{
      { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 }, { 0, 2 }, { 1, 3 }, { 0, 1 }, { 2, 3 }, { 4, 6 }, { 5, 7 }, { 4, 5 }, { 6, 7 }
    }};
    static constexpr auto diagonals = std::array<std::array<uint8_t, 2>, 12>{{
      { 4, 2 }, { 6, 0 }, { 5, 3 }, { 7, 1 }, { 4, 1 }, { 5, 0 }, { 6, 3 }, { 7, 2 }, { 2, 1 }, { 3, 0 }, { 6, 5 }, { 7, 4 }
    }};
    static constexpr auto faces = std::array<QuadrilateralFaceInfo, 6>{{
      QuadrilateralFaceInfo{{  0,  2,  4,  8, 12, 13 }},
      QuadrilateralFaceInfo{{  1,  3,  5,  9, 14, 15 }},
      QuadrilateralFaceInfo{{  0,  1,  6, 10, 16, 17 }},
      QuadrilateralFaceInfo{{  2,  3,  7, 11, 18, 19 }},
      QuadrilateralFaceInfo{{  4,  5,  6,  7, 20, 21 }},
      QuadrilateralFaceInfo{{  8,  9, 10, 11, 22, 23 }}
    }};
  };

  struct PrismInfo {
    static constexpr auto edges = std::array<std::array<uint8_t, 2>, 9>{{
      { 0, 3 }, { 1, 4 }, { 2, 5 }, { 0, 1 }, { 0, 2 }, { 1, 2 }, { 3, 4 }, { 3, 5 }, { 4, 5 }
    }};
    static constexpr auto diagonals = std::array<std::array<uint8_t, 2>, 6>{{
      { 3, 1 }, { 4, 0 }, { 3, 2 }, { 5, 0 }, { 4, 2 }, { 5, 1 }
    }};
    static constexpr auto faces = std::make_tuple(
      QuadrilateralFaceInfo{{  0,  1,  3,  6,  9, 10 }},
      QuadrilateralFaceInfo{{  0,  2,  4,  7, 11, 12 }},
      QuadrilateralFaceInfo{{  1,  2,  5,  8, 13, 14 }},
      TriangleFaceInfo{{ 3, 4, 5 }},
      TriangleFaceInfo{{ 6, 7, 8 }}
    );
  };

  struct PyramidInfo {
    static constexpr auto edges = std::array<std::array<uint8_t, 2>, 8>{{
      { 0, 2 }, { 1, 3 }, { 0, 1 }, { 2, 3 }, { 0, 4 }, { 1, 4 }, { 2, 4 }, { 3, 4 }
    }};
    static constexpr auto diagonals = std::array<std::array<uint8_t, 2>, 2>{{
      { 2, 1 }, { 3, 0 }
    }};
    static constexpr auto faces = std::make_tuple(
      QuadrilateralFaceInfo{{ 0, 1, 2, 3, 8, 9 }},
      TriangleFaceInfo{{ 0, 4, 6 }},
      TriangleFaceInfo{{ 1, 5, 7 }},
      TriangleFaceInfo{{ 2, 4, 5 }},
      TriangleFaceInfo{{ 3, 6, 7 }}
    );
  };

  /**
   * \brief Setup orientations of all (required faces) from vertex ids.
   *
   * \tparam handle2dFaces Enable computation of 2d face orientations
   * \tparam GeometryTypeInfo Type describing the geometry of the element
   * \param vertexIds A random access range of less-than comparable vertex ids.
   */
  template<bool handle2dFaces, class GeometryTypeInfo>
  static constexpr Data setup(const auto& vertexIds)
  {
    constexpr auto edges = GeometryTypeInfo::edges;

    if constexpr(not handle2dFaces)
      return compare(vertexIds, edges);
    else
    {
      constexpr auto diagonals = GeometryTypeInfo::diagonals;
      constexpr auto faces = GeometryTypeInfo::faces;

      // Do required vertex comparisons
      auto pattern = (compare(vertexIds, diagonals) << edges.size()) | compare(vertexIds, edges);

      // Compute edge orientation-index of each edge by shifting the respective comparison results
      auto edgeOrientations = uint64_t(pattern & ((1u << edges.size()) - 1));

      // Compute orientation-index of each face and shift it to the appropriate position.
      auto faceOrientations = Dune::unpackIntegerSequence([&](auto... face) {
        return ( (uint64_t(std::get<face>(faces).orientationIndex(pattern)) << facetBitOffset(face)) | ... );
      }, std::make_index_sequence<std::tuple_size_v<decltype(faces)>>{});

      return edgeOrientations | faceOrientations;
    }
  }

public:

  /**
   * \brief Default construct FaceOrientations with index 0
   */
  FaceOrientations() = default;

  /**
   * \brief Construct FaceOrientations for given vertex ids
   *
   * \param geometryType GeometryType of the element
   * \param vertexIds Range of global vertex ids for all element vertices
   * \param codimensions Dune::index_constants for all requested codimensions
   *
   * The orientation will only be computed for sub-entities of the requested
   * codimensions. Codimensions larger than the grid dimension will be ignored.
   *
   * \note
   * The entries of \p vertexIds will be accessed multiple times. If the ids
   * are obtained from an `IndexSet` or `IdSet` of a grid, this is in general
   * costly. In this case the ids should be cached before passing them to
   * the constructor, such that `vertexIds[k]` is a cheap lookup.
   */
  template <class VertexIds, std::size_t... codims>
  FaceOrientations(const Dune::GeometryType& geometryType, const VertexIds& vertexIds, const Dune::index_constant<codims>&... codimensions)
    : data_(0)
  {
    if constexpr ((dim <= 1) or (sizeof...(codims)==0) or ((codims>=dim) && ...) or ((codims==0) && ...))
      return;

    // Check if 2d face orientations have to be computed
    constexpr bool handle2dFaces = (dim==3) and ((codims==(dim-2)) || ...);

    if constexpr (dim==2)
    {
      if (geometryType.isTriangle())
        data_ = setup<handle2dFaces, TriangleInfo>(vertexIds);
      else if (geometryType.isQuadrilateral())
        data_ = setup<handle2dFaces, QuadrilateralInfo>(vertexIds);
    }
    if constexpr (dim==3)
    {
      if (geometryType.isTetrahedron())
        data_ = setup<handle2dFaces, TetrahedronInfo>(vertexIds);
      else if (geometryType.isHexahedron())
        data_ = setup<handle2dFaces, HexahedronInfo>(vertexIds);
      else if (geometryType.isPrism())
        data_ = setup<handle2dFaces, PrismInfo>(vertexIds);
      else if (geometryType.isPyramid())
        data_ = setup<handle2dFaces, PyramidInfo>(vertexIds);
    }
  }

  /**
   * \brief Return index of the orientation for the given face
   */
  std::size_t faceOrientationIndex(std::size_t subEntity, std::size_t codim) const
  {
    if ((dim>=2) and (codim == dim-1))
      return data_[subEntity];
    if ((dim==3) and (codim == 1))
      return ((data_ >> facetBitOffset(subEntity)) & singleFacetMask).to_ulong();
    return 0;
  }

private:

  Data data_;
};



/**
 * \brief A class for permuting Lagrange DOFs of arbitrary order for dimensions 1,2,3
 *
 * \tparam IndexIdSet An IndexSet or IdSet used to define globally unique face orientations
 *
 * This class can be used to permute local Lagrange DOFs to get local per-face
 * DOF indices that are unique among adjacent elements.
 * While permutation of edge DOFs corresponds to a simple flip, permutation of
 * DOFs associated to triangular and quadrilateral faces is more involved and
 * thus looked up from pre-computed tables.
 */
template<class IndexIdSet>
class LagrangeFaceDOFPermutation
{
  static constexpr int dim = IndexIdSet::dimension;

  // The following methods pre-compute the tables for renumbering the face DOFs.
  // The rows of a table correspond to the local orientations which are indexed
  // using the face orientation index as provided by the FaceOrientations class.
  // Each row stores the local indices of the face DOF indices wrt the global orientation.
  // I.e. given the table T, a local face DOF index i with respect to the
  // local orientation j, the globally unique index of this DOF with respect to
  // the global face orientation is T[j][i].
  //
  // The computation of the table is based on the following observation:
  // Assume that F_j is the transformation mapping the global orientation
  // of the face to its local orientation with index j. Now let p_i an
  // interpolation point in the face with local index i. Then the
  // globally oriented index of the basis function associated to p_i
  // is obtained as the local index of the point F_j(p_i). Hence we can
  // compute the renumbering table T[j][i] as follows:
  // For given local orientation j and locally oriented DOF index i
  // we first compute the point p_i, then we apply the transformation
  // F_j (not its inverse as one might guess at first sight) which
  // consists of rotations and zero or one reflection and use the index
  // of the obtained point.

  // Compute table of all possible permuted triangle DOF indices
  static auto globallyOrientedTriangleDOFTable(int order)
  {
    auto dofPermutation = std::array<std::vector<std::size_t>, 8>();
    // Number of DOFs on the base line
    std::size_t m = order-2;
    // Total number of DOFs
    std::size_t n = m*(m+1)/2;
    if (order<3)
      return dofPermutation;
    // In order to reflect we need to apply the transformation
    // from global to local orientation as documented in the
    // FaceOrientations class for each face orientation index.
    // To do this we first map flat DOF indices to barycentric
    // multi-indices wrt. the vertices and summing up to m-1.
    // Then all transformations can be represented by flips
    // of the components for the barycentric multi-index.
    using BarycentricIndex = std::array<std::size_t, 3>;
    auto barycentricIndices = std::vector<BarycentricIndex>();
    for(auto i : Dune::range(m))
      for(auto j : Dune::range(m-i))
        barycentricIndices.push_back(BarycentricIndex{m-1-(i+j), j, i});
    auto flatToBarycentric = [&](auto i) { return barycentricIndices[i]; };
    auto barycentricToFlat = [&](auto b) { return b[1] + m*b[2] - b[2]*(b[2]-1)/2; };
    // Loop of all 8 orientations
    for(auto j : Dune::range(8))
    {
      dofPermutation[j].resize(n);
      for(auto i : Dune::range(n))
      {
        auto b = flatToBarycentric(i);
        // Bit 0 and 1: Number of counter-clockwise vertex-wise rotations
        if ((j & 0b011) == 1)
        {
          // The counter-clockwise rotation by one vertex can be decomposed
          // into two reflections.
          std::swap(b[0], b[1]);
          std::swap(b[0], b[2]);
        }
        if ((j & 0b011) == 2)
        {
          // The counter-clockwise rotation by two vertices is the inverse
          // of the rotation by one vertex and can thus be decomposed into
          // the same two reflections in opposite order.
          std::swap(b[0], b[2]);
          std::swap(b[0], b[1]);
        }
        // Bit 2: Reflect across xy-diagonal
        if (j & 0b100)
          std::swap(b[1], b[2]);
        dofPermutation[j][i] = barycentricToFlat(b);
      }
    }
    return dofPermutation;
  }

  // Compute table of all possible permuted quadrilateral DOF indices
  static auto globallyOrientedQuadrilateralDOFTable(int order)
  {
    auto dofPermutation = std::array<std::vector<std::size_t>, 8>();
    if (order<2)
      return dofPermutation;
    // Number of DOFs on the base line
    std::size_t m = order-1;
    // Total number of DOFs
    std::size_t n = m*m;
    // In order to reflect we map the flat DOF index into a cartesian
    // multi-index wrt. the x- and y-axis.
    using CartesianIndex = std::array<std::size_t, 2>;
    auto flatToCartesian = [&](auto i) { return CartesianIndex{i % m, i / m}; };
    auto cartesianToFlat = [&](auto c) { return c[0] + m*c[1]; };
    for(auto j : Dune::range(8))
    {
      dofPermutation[j].resize(n);
      for(auto i : Dune::range(n))
      {
        auto c = flatToCartesian(i);
        // Bit 0 and 1: Number of counter-clockwise vertex-wise rotations
        if ((j & 0b011) == 1)
        {
          std::swap(c[0], c[1]);
          c[0] = m-1-c[0];
        }
        if ((j & 0b011) == 2)
        {
          c[0] = m-1-c[0];
          c[1] = m-1-c[1];
        }
        if ((j & 0b011) == 3)
        {
          c[0] = m-1-c[0];
          std::swap(c[0], c[1]);
        }
        // Bit 2: Reflect across xy-diagonal
        if (j & 0b100)
          std::swap(c[0], c[1]);
        dofPermutation[j][i] = cartesianToFlat(c);
      }
    }
    return dofPermutation;
  }

  std::size_t order() const
  {
    return order_;
  }

  /*
   * Type used to store local per-face indices.
   *
   * Since the maximal number of face DOFs is n=(order-1)*(order-1),
   * this type must be able to represent the range 0,...,n-1.
   */
  using FaceIndexType = unsigned char;

public:

  /**
   * \brief Maximal supported polynomial order
   *
   * This is limited by the internally used type to represent
   * face-local indices of DOFs.
   */
  static constexpr unsigned int maxOrder3d = 17;

  /**
   * \param indexSet The gridView indexSet containing the elements and vertices
   * \param order The polynomial order of the shape functions
   */
  LagrangeFaceDOFPermutation(const IndexIdSet& indexSet, int order)
    : indexIdSet_(&indexSet)
    , order_(order)
    , facetFlipTable_((dim < 3) ? 0 : std::max(0, (order-1)*(order-1)))
  {
    if constexpr (dim == 3)
    {
      // Fill table with all possible permuted 2d DOF indices.
      // This is indexed with the faceOrientationIndex which first
      // enumerates the orientations of triangles and then the ones
      // of quadrilateral.
      auto triangleFlipTable = globallyOrientedTriangleDOFTable(order);
      auto quadrilateralFlipTable = globallyOrientedQuadrilateralDOFTable(order);
      for(std::size_t k : Dune::range(8))
        for(std::size_t i : Dune::range(triangleFlipTable[k].size()))
          facetFlipTable_(k,i) = triangleFlipTable[k][i];
      for(std::size_t k : Dune::range(8))
        for(std::size_t i : Dune::range(quadrilateralFlipTable[k].size()))
          facetFlipTable_(8+k,i) = quadrilateralFlipTable[k][i];
    }
  }

  /**
   * \brief Compute \ref FaceOrientations for grid elements
   *
   * The returned \ref FaceOrientations object encodes the orientations
   * of all faces of the given element wrt. to the globally unique
   * orientation provided by the index/id set and can be used to
   * compute permuted face DOF indices using \ref permuteFaceDOF
   */
  template <class Element>
  FaceOrientations<dim> computeFaceOrientations(const Element& element) const
  {
    using namespace Dune::Indices;
    auto k = order();
    if ((dim==1) or (k<3))
      return FaceOrientations<dim>();
    else
    {
      // Cache the vertex ids/indices, because this is faster than accessing
      // them multiple times.
      auto vertexId = [&](auto i) {
        if constexpr (requires { indexIdSet_->subIndex(element, 0, dim); })
          return indexIdSet_->subIndex(element, i, dim);
        else if constexpr (requires { indexIdSet_->subId(element, 0, dim); })
          return indexIdSet_->subId(element, i, dim);
      };
      using Index = std::decay_t<decltype(vertexId(0))>;
      auto cachedVertexIds = std::array<Index, Dune::power(2, dim)>{};
      for(auto i : Dune::range(element.subEntities(dim)))
        cachedVertexIds[i] = vertexId(i);

      if ((k==3) and element.type().isTetrahedron())
        return FaceOrientations<dim>(element.type(), cachedVertexIds, _2);
      else
        return FaceOrientations<dim>(element.type(), cachedVertexIds, _2, _1);
    }
  }

  /**
   * \brief Compute permuted index of a face DOF
   *
   * \param subEntity The index of the subentity the DOF is associated to
   * \param codim The codim of the subentity the DOF is associated to
   * \param index The local index of the DOF within the subentity
   * \param orientations A \ref FaceOrientations object obtained by computeFaceOrientations
   *
   * \returns The permuted local index of the DOF within the subentity
   *
   * The resulting local DOF index is permuted to match the global orientation
   * induced by the index/id set. I.e. it is guaranteed to be consistent among
   * all adjacent grid elements.
   */
  unsigned int permuteFaceDOF(unsigned int subEntity, unsigned int codim, unsigned int index, const FaceOrientations<dim>& orientations) const
  {
    auto k = order();
    if constexpr(dim == 1)
      return index;
    if constexpr(dim == 2)
    {
      // Flip edge DOFs if reorientation is needed
      if ((k>2) and (codim == 1) and orientations.faceOrientationIndex(subEntity, codim))
        return k-2-index;
      return index;
    }
    if constexpr(dim == 3)
    {
      if (k>2)
      {
        // Flip edge DOFs if reorientation is needed
        if ((codim == 2) and orientations.faceOrientationIndex(subEntity, codim))
          return k-2-index;
        // Permute 2d facet DOFs according to lookup table
        if (codim == 1)
          return facetFlipTable_(orientations.faceOrientationIndex(subEntity, codim), index);
      }
      return index;
    }
  }

  /**
   * \brief Compute permuted index of a face DOF
   *
   * \param localKey A \ref Dune::LocalKey identifying a local DOF
   * \param orientations A \ref FaceOrientations object obtained by computeFaceOrientations
   *
   * \returns The permuted local index of the DOF within the subentity
   *
   * The resulting local DOF index is permuted to match the global orientation
   * induced by the index/id set. I.e. it is guaranteed to be consistent among
   * all adjacent grid elements.
   */
  unsigned int permuteFaceDOF(const Dune::LocalKey& localKey, const FaceOrientations<dim>& orientations) const
  {
    return permuteFaceDOF(localKey.subEntity(), localKey.codim(), localKey.index(), orientations);
  }

private:
  const IndexIdSet* indexIdSet_;
  std::size_t order_;
  Std::mdarray<FaceIndexType, Std::extents<std::size_t, 16, std::dynamic_extent>> facetFlipTable_;
};

} // namespace Experimental



// *****************************************************************************
// This is the reusable part of the LagrangeBasis. It contains
//
//   LagrangePreBasis
//   LagrangeNode
//
// The pre-basis allows to create the others and is the owner of possible shared
// state. These components do _not_ depend on the global basis and local view
// and can be used without a global basis.
// *****************************************************************************

template<typename GV, int k, typename R=double>
class LagrangeNode;

template<typename GV, int k, typename R=double>
class LagrangePreBasis;


namespace Impl {

template<int dim, class IndexSet>
void checkLagrangePreBasisOrder(const IndexSet& indexSet, unsigned int order)
{
  if constexpr (dim == 3)
  {
    if ((order > 2) and (indexSet.size(Dune::GeometryTypes::pyramid) > 0))
      DUNE_THROW(RangeError, "Polynomial order >2 is not supported for grids containing pyramid elements.");
    if ((order > 2) and (indexSet.size(Dune::GeometryTypes::prism) > 0))
      DUNE_THROW(RangeError, "Polynomial order >2 is not supported for grids containing prism elements.");
  }
}

} // namespace Impl



/**
 * \brief A pre-basis for a PQ-lagrange bases with given order
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * \tparam GV  The grid view that the FE basis is defined on
 * \tparam k   The polynomial order of ansatz functions; -1 means 'order determined at run-time'
 * \tparam R   Range type used for shape function values
 *
 * \note
 * For 3d grids the order is limited to 2 if the grid contains
 * prism and pyramid elements, otherwise to 17.
 * For all grids in 1d and 2d any order is supported.
 *
 * \warning
 * For pyramid elements in 3d, the shape functions are piecewise polynomials
 * with discontinuous gradients along the diagonal through the origin.
 */
template<typename GV, int k, typename R>
class LagrangePreBasis :
  public LeafPreBasisMixin< LagrangePreBasis<GV,k,R> >
{
  static const int dim = GV::dimension;
  static const bool useDynamicOrder = (k<0);

  static Dune::MCMGLayout dofLayout(unsigned int order)
  {
    return [order](Dune::GeometryType type, int dim) -> std::size_t {
      if (order==0)
        return type.dim() == dim;
      if (type.isSimplex())
        return Dune::binomial(order-1, type.dim());
      if (type.isCube())
        return Dune::power(order-1, type.dim());
      if (type.isPyramid())
        return 0;
      if (type.isPrism() and (order>1))
        return (order-1)*(order-1)*(order-2)/2;
      return 0;
    };
  }

  using FaceDOFPermutation = Experimental::LagrangeFaceDOFPermutation<typename GV::Grid::GlobalIdSet>;

public:

  //! The grid view that the FE basis is defined on
  using GridView = GV;

  //! Type used for indices and size information
  using size_type = std::size_t;

  //! Template mapping root tree path to type of created tree node
  using Node = LagrangeNode<GV, k, R>;

  //! Constructor for a given grid view object with compile-time order
  LagrangePreBasis(const GridView& gv)
    : LagrangePreBasis(gv, std::numeric_limits<unsigned int>::max())
  {}

  //! Constructor for a given grid view object and run-time order
  LagrangePreBasis(const GridView& gv, unsigned int runTimeOrder)
    : gridView_(gv)
    , order_(runTimeOrder)
    , mapper_(gridView_, dofLayout(useDynamicOrder ? runTimeOrder : k))
    , faceDOFPermutation_(gridView_.grid().globalIdSet(), useDynamicOrder ? runTimeOrder : k)
  {
    if (!useDynamicOrder && runTimeOrder!=std::numeric_limits<unsigned int>::max())
      DUNE_THROW(RangeError, "Template argument k has to be -1 when supplying a run-time order!");
    Impl::checkLagrangePreBasisOrder<dim>(gridView_.indexSet(), order());
    if ((dim == 3) and (order() > FaceDOFPermutation::maxOrder3d))
      DUNE_THROW(RangeError, "Polynomial order >" << FaceDOFPermutation::maxOrder3d << " is not supported in 3d");
  }

  //! Initialize the global indices
  void initializeIndices()
  {}

  //! Obtain the grid view that the basis is defined on
  const GridView& gridView() const
  {
    return gridView_;
  }

  //! Update the stored grid view, to be called if the grid has changed
  void update (const GridView& gv)
  {
    Impl::checkLagrangePreBasisOrder<dim>(gv.indexSet(), order());
    gridView_ = gv;
    mapper_.update(gridView_);
    faceDOFPermutation_ = FaceDOFPermutation(gridView_.grid().globalIdSet(), order());
  }

  /**
   * \brief Create tree node
   */
  Node makeNode() const
  {
    return Node{order()};
  }

  //! Get the total dimension of the space spanned by this basis
  size_type dimension() const
  {
    return mapper_.size();
  }

  //! Get the maximal number of DOFs associated to node for any element
  size_type maxNodeSize() const
  {
    // That cast to unsigned int is necessary because GV::dimension is an enum,
    // which is not recognized by the power method as an integer type...
    return power(order()+1, (unsigned int)GV::dimension);
  }

  template<class Node, class It>
  It indices(const Node& node, It it) const
  {
    const auto& element = node.element();
    const auto& localCoefficients = node.finiteElement().localCoefficients();

    // Short-cut for order 1 since directly using the IndexSet is cheaper than the Mapper.
    if (order() == 1)
    {
      for(auto localIndex : Dune::range(localCoefficients.size()))
      {
        auto localKey = localCoefficients.localKey(localIndex);
        auto globalIndex = mapper_.gridView().indexSet().subIndex(element, localKey.subEntity(), localKey.codim());
        *it = {{ (size_type)(globalIndex) }};
        ++it;
      }
      return it;
    }

    // Precompute orientations of all faces
    auto faceOrientations = faceDOFPermutation_.computeFaceOrientations(element);
    for(auto localIndex : Dune::range(localCoefficients.size()))
    {
      auto localKey = localCoefficients.localKey(localIndex);
      auto globalIndex = mapper_.subIndex(element, localKey.subEntity(), localKey.codim());
      globalIndex += faceDOFPermutation_.permuteFaceDOF(localKey, faceOrientations);
      *it = {{ (size_type)(globalIndex) }};
      ++it;
    }
    return it;
  }

  //! Polynomial order used in the local Lagrange finite-elements
  unsigned int order() const
  {
    return (useDynamicOrder) ? order_ : k;
  }

protected:
  GridView gridView_;

  // Run-time order, only valid if k<0
  unsigned int order_;

  Dune::MultipleCodimMultipleGeomTypeMapper<GridView> mapper_;
  FaceDOFPermutation faceDOFPermutation_;
};



template<typename GV, int k, typename R>
class LagrangeNode :
  public LeafBasisNode
{
  static constexpr int dim = GV::dimension;

  // A simple cache handing storing exactly one LFE.  This can be
  // used for grids with only a single element type. In contrast to
  // StaticLagrangeLocalFiniteElementCache this also supports
  // Lagrange*LocalFiniteElement with run-time order.
  template <class LFE>
  class SingleLocalFiniteElementCache
  {
    LFE lfe_;
  public:
    using FiniteElementType = LFE;

    template<class... Args>
    SingleLocalFiniteElementCache(Args&&... args)
      : lfe_(std::forward<Args>(args)...)
    {}

    //! Obtain the cached local finite-element.
    const FiniteElementType& get ([[maybe_unused]] Dune::GeometryType type) const
    {
      return lfe_;
    }
  };

  // Utility function to construct the FiniteElementCache type.
  // Since the function is just a helper to generate a type,
  // it hands out a MetaType<T> instead of a raw T.
  static constexpr auto makeCacheType()
  {
    using D = typename GV::ctype;
    if constexpr (Dune::Capabilities::hasSingleGeometryType<typename GV::Grid>::v)
    {
      constexpr auto type = Dune::GeometryType(Dune::Capabilities::hasSingleGeometryType<typename GV::Grid>::topologyId, GV::dimension);
      if constexpr (type.isSimplex())
        return Dune::MetaType<SingleLocalFiniteElementCache<Dune::LagrangeSimplexLocalFiniteElement<D,R,dim,k>>>{};
      else if constexpr (type.isCube())
        return Dune::MetaType<SingleLocalFiniteElementCache<Dune::LagrangeCubeLocalFiniteElement<D,R,dim,k>>>{};
      else if constexpr (type.isPrism())
        return Dune::MetaType<SingleLocalFiniteElementCache<Dune::LagrangePrismLocalFiniteElement<D,R,k>>>{};
      else if constexpr (type.isPyramid())
        return Dune::MetaType<SingleLocalFiniteElementCache<Dune::LagrangePyramidLocalFiniteElement<D,R,k>>>{};
    }
    else
      return Dune::MetaType<Dune::LagrangeLocalFiniteElementCache<D,R,dim,k>>{};
  }

  using FiniteElementCache = typename decltype(makeCacheType())::type;

public:

  using size_type = std::size_t;
  using Element = typename GV::template Codim<0>::Entity;
  using FiniteElement = typename FiniteElementCache::FiniteElementType;

  //! Constructor without order (uses the compile-time value)
  LagrangeNode() :
    LagrangeNode(k)
  {}

  //! Constructor with a run-time order
  LagrangeNode(unsigned int order) :
    cache_(order),
    finiteElement_(nullptr),
    element_(nullptr)
  {}

  //! Return current element, throw if unbound
  const Element& element() const
  {
    return *element_;
  }

  /** \brief Return the LocalFiniteElement for the element we are bound to
   *
   * The LocalFiniteElement implements the corresponding interfaces of the dune-localfunctions module
   */
  const FiniteElement& finiteElement() const
  {
    return *finiteElement_;
  }

  //! Bind to element.
  void bind(const Element& e)
  {
    element_ = &e;
    finiteElement_ = &(cache_.get(element_->type()));
    this->setSize(finiteElement_->size());
  }

protected:

  FiniteElementCache cache_;
  const FiniteElement* finiteElement_;
  const Element* element_;
};



namespace BasisFactory {

/**
 * \brief Create a pre-basis factory that can create a  Lagrange pre-basis
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * \tparam k   The polynomial order of the ansatz functions; -1 means 'order determined at run-time'
 * \tparam R   The range type of the local basis
 */
template<std::size_t k, typename R=double>
auto lagrange()
{
  return [](const auto& gridView) {
    return LagrangePreBasis<std::decay_t<decltype(gridView)>, k, R>(gridView);
  };
}

/**
 * \brief Create a pre-basis factory that can create a  Lagrange pre-basis with a run-time order
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * \tparam R   The range type of the local basis
 */
template<typename R=double>
auto lagrange(int order)
{
  return [=](const auto& gridView) {
    return LagrangePreBasis<std::decay_t<decltype(gridView)>, -1, R>(gridView, order);
  };
}

} // end namespace BasisFactory



/** \brief Nodal basis of a scalar k-th-order Lagrangean finite element space
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * All arguments passed to the constructor will be forwarded to the constructor
 * of LagrangePreBasis.
 *
 * \note
 * For 3d grids containing prism and pyramid elements only order
 * 1 and 2 are supported. For all other grids in 1d, 2d, 3d any
 * order is supported.
 *
 * \warning
 * For pyramid elements in 3d, the shape functions are piecewise polynomials
 * with discontinuous gradients along the diagonal through the origin.
 *
 * \tparam GV The GridView that the space is defined on
 * \tparam k The order of the basis; -1 means 'order determined at run-time'
 * \tparam R The range type of the local basis
 */
template<typename GV, int k=-1, typename R=double>
using LagrangeBasis = DefaultGlobalBasis<LagrangePreBasis<GV, k, R> >;





} // end namespace Functions
} // end namespace Dune


#endif // DUNE_FUNCTIONS_FUNCTIONSPACEBASES_LAGRANGEBASIS_HH

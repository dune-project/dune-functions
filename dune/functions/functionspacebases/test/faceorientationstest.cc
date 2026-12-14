// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#include <config.h>

#include <algorithm>
#include <array>
#include <bitset>
#include <cstddef>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/indices.hh>
#include <dune/common/rangeutilities.hh>
#include <dune/common/test/testsuite.hh>

#include <dune/geometry/type.hh>
#include <dune/geometry/referenceelements.hh>

#include <dune/functions/functionspacebases/lagrangebasis.hh>



template<int dim, class VertexIds>
std::size_t faceOrientationIndex(Dune::GeometryType geometryType, const VertexIds& ids, std::size_t subEntity, std::size_t codim)
{
  const auto& re = Dune::referenceElement<double,dim>(geometryType);

  auto n = re.size(subEntity, codim, dim);

  // Copy subentity vertex indices, because re.subEntities(subEntity, codim, dim)
  // does not provide operator[].
  auto subEntityVertices = std::array<std::size_t, 4>{};
  for(auto k : Dune::range(n))
    subEntityVertices[k] = re.subEntity(subEntity, codim, k, dim);

  // Edge: The "orientation" is the flag indicating if we need to flip.
  if ((dim >= 2) and (codim == dim-1))
    return ids[subEntityVertices[0]] > ids[subEntityVertices[1]];

  // Face: The "orientation index" is a binary encoding of
  // - Number of counter clockwise rotations (bit 0 and 1)
  // - Number of reflections (bit 2)
  // - Face type (bit 3)
  if ((dim == 3) and (codim == dim-2))
  {
    bool isQuadrilateral = re.type(subEntity, dim-2).isQuadrilateral();

    // For a quadrilateral we need to renumber, since the vertices
    // are not enumerated counter-clockwise.
    auto ccToDune = std::array<std::size_t, 4>{0, 1, 2, 3};
    if (isQuadrilateral)
      ccToDune = std::array<std::size_t, 4>{0, 1, 3, 2};

    // Find vertex with smallest id
    std::size_t i_min = n-1;
    for(auto i: Dune::range(n-1))
      if (ids[subEntityVertices[ccToDune[i]]] < ids[subEntityVertices[ccToDune[i_min]]])
        i_min = i;

    // Counter clockwise rotations to map i_min to 0
    std::size_t rotations = (n - i_min) % n;

    // Possibly reflect to map the neighbor of i_min with smallest id to 1.
    bool reflection = ids[subEntityVertices[ccToDune[(i_min + n - 1) % n]]] < ids[subEntityVertices[ccToDune[(i_min + 1) % n]]];

    return (isQuadrilateral << 3) | (reflection << 2) | rotations;
  }

  return 0;
}



template<int dim>
Dune::TestSuite testFaceOrientations(Dune::GeometryType geometryType)
{
  auto test = Dune::TestSuite(std::string("Check with ") + (std::stringstream() << geometryType).str());

  using namespace Dune::Indices;

  // Generate an initial consecutive vertex enumeration
  const auto& re = Dune::referenceElement<double,dim>(geometryType);
  auto n = re.size(dim);
  auto ids = std::vector<std::size_t>(n);
  for(auto k : Dune::range(n))
    ids[k] = k;

  // Utility to output permutation on error
  auto printPermutation = [&]() {
    auto stream = std::stringstream();
    stream << "[";
    for(auto k : Dune::range(ids.size()))
      stream << ids[k] << ( (k+1<ids.size()) ? "," : "]");
    return stream.str();
  };

  // Loop over all permutations of the vertex enumeration
  do
  {
    // Compute the FaceOrientations object that should be checked
    auto orientations = Dune::Functions::Experimental::FaceOrientations<dim>(geometryType, ids, _1, _2);

    // Loop over all codimensions 0<codim<dim
    for(auto codim : Dune::range(1, dim))
    {
      // Loop over subentities of codimension
      for(auto subEntity : Dune::range(re.size(codim)))
      {
        // Compare face orientation provided by FaceOrientations class with manually computed one.
        auto o_FaceOrientations = orientations.faceOrientationIndex(subEntity, codim);
        auto o_manual = faceOrientationIndex<dim>(geometryType, ids, subEntity, codim);
        test.check(o_FaceOrientations == o_manual)
          << "Mismatch of subentity orientation"
          << std::endl << "  Geometry    : " << geometryType
          << std::endl << "  Permutation : " << printPermutation()
          << std::endl << "  Codim       : " << codim
          << std::endl << "  Subentity   : " << subEntity
          << std::endl << "  Orientation : " << std::bitset<64>(o_manual)
          << std::endl << "  Computed    : " << std::bitset<64>(o_FaceOrientations);
      }
    }
  }
  while (std::next_permutation(ids.begin(), ids.end()));

  return test;
}



// Generate the lookup table for orientations of n vertices.
// For any permutation of n vertex ids
// and a list of m vertex id comparisons
// this computes a lookup table with 2^m entries.
// The lookup index is a binary representation of the m
// comparison results for each permutation.
// The table entry at this index encodes the automorphisms
// to map the vertex id permutation to the canonical vertex
// order. Only n=3 and 4 are supported.
// The canonical order is defined by the ccToDune list which
// maps a counter clockwise vertex order to the canonical order.
template<class C, std::size_t m, class I, std::size_t n>
constexpr auto generateLookupTable(std::array<C, m> comp, std::array<I, n> ccToDune)
{
  // Initialize table
  auto lookupTable = std::array<std::size_t, (1 << m) >();

  // Initialize identity permutation
  auto ids = std::array<int, n>{};
  for(auto i: Dune::range(n))
    ids[i] = i;

  // Loop over all permutations of the triangle vertex ids
  do
  {
    // Find index i_min of vertex with smallest id
    std::size_t i_min = n-1;
    for(auto i: Dune::range(n-1))
      if (ids[ccToDune[i]] < ids[ccToDune[i_min]])
        i_min = i;

    // Counter clockwise rotations to map i_min to 0
    std::size_t rotations = (n - i_min) % n;

    // Possibly reflect to map the neighbor of i_min with smallest id to 1.
    bool reflection = ids[ccToDune[(i_min + n - 1) % n]] < ids[ccToDune[(i_min + 1) % n]];

    bool isQuadrilateral = (n == 4);

    // Compute face orientation index from rotation, reflection, and isQuadrilateral flag
    std::size_t orientation = (isQuadrilateral << 3) | (reflection << 2) | rotations;

    // Now compute the comparison results for the permutation
    // and use its binary representation as lookup index.
    std::size_t comparisonResults = 0;
    for(auto i: Dune::range(comp.size()))
      comparisonResults += (ids[comp[i][1]] < ids[comp[i][0]]) << i;

    lookupTable[comparisonResults] = orientation;
  }
  while (std::next_permutation(ids.begin(), ids.end()));

  return lookupTable;
}



// Generate the lookup table for triangle orientations.
// For a given list of vertex ids, this table uses a binary
// representation of vertex id comparison results along the edges
// as lookup index and maps this index to the
// face orientation index which encodes the automorphis to
// map the vertex id permutation to the vertex order in the
// reference element.
constexpr auto generateTriangleLookupTable()
{
  // List of vertex id comparisons needed for the triangle
  auto comp = std::array<std::array<std::size_t, 2>, 3>{{
    {0, 1}, // Edge 0
    {0, 2}, // Edge 1
    {1, 2}  // Edge 2
  }};

  // Translation from counter-clockwise vertex numbering to reference element vertex numbering.
  // For the triangle this happens to be the identity.
  auto ccToDune = std::array<std::size_t, 3>{0, 1, 2};

  return generateLookupTable(comp, ccToDune);
}



// Generate th lookup tables for quadrilateral orientations.
// For a given list of vertex ids, this table uses a binary
// representation of vertex id comparison results along the edges
// and diagonals as lookup index and maps this index to the
// face orientation index which encodes the automorphis to
// map the vertex id permutation to the vertex order in the
// reference element.
constexpr auto generateQuadrilateralLookupTable()
{
  // List of vertex id comparisons needed for the quadrilateral
  auto comp = std::array<std::array<std::size_t, 2>, 6>{{
    {0, 2}, // Edge 0
    {1, 3}, // Edge 1
    {0, 1}, // Edge 2
    {2, 3}, // Edge 3
    {2, 1}, // Diagonal north-west to south-east
    {3, 0}  // Diagonal north-east to south-west
  }};

  // Translation from counter-clockwise vertex numbering to reference element vertex numbering
  auto ccToDune = std::array<std::size_t, 4>{0, 1, 3, 2};

  return generateLookupTable(comp, ccToDune);
}



int main (int argc, char* argv[])
{
  Dune::MPIHelper::instance(argc, argv);

  {
    constexpr auto table = generateTriangleLookupTable();
    std::cout << "Lookup table for triangle orientations:\n{\n";
    for(auto i : Dune::range(table.size()))
      std::cout << std::setw(2) << table[i] << (i<(table.size()-1) ? ", " : "") << (i%8==7 ? "\n" : "" );
    std::cout << "}" << std::endl;
  }

  {
    constexpr auto table = generateQuadrilateralLookupTable();
    std::cout << "Lookup table for quadrilateral orientations:\n{\n";
    for(auto i : Dune::range(table.size()))
      std::cout << std::setw(2) << table[i] << (i<(table.size()-1) ? ", " : "") << (i%8==7 ? "\n" : "" );
    std::cout << "}" << std::endl;
  }

  Dune::TestSuite test;

  test.subTest(testFaceOrientations<1>(Dune::GeometryTypes::line));

  test.subTest(testFaceOrientations<2>(Dune::GeometryTypes::triangle));
  test.subTest(testFaceOrientations<2>(Dune::GeometryTypes::quadrilateral));

  test.subTest(testFaceOrientations<3>(Dune::GeometryTypes::tetrahedron));
  test.subTest(testFaceOrientations<3>(Dune::GeometryTypes::hexahedron));
  test.subTest(testFaceOrientations<3>(Dune::GeometryTypes::prism));
  test.subTest(testFaceOrientations<3>(Dune::GeometryTypes::pyramid));

  return test.exit();
}

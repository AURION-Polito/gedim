#ifndef __TEST_OCTATREE_UTILITIES_H
#define __TEST_OCTATREE_UTILITIES_H

#include <gmock/gmock-matchers.h>
#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include "Eigen/Eigen"
#include "GeometryUtilities.hpp"
#include "MeshUtilities.hpp"
#include "OctatreeUtilities.hpp"
#include "VtkMeshExporter.hpp"

using namespace testing;
using namespace std;

namespace GedimUnitTesting
{
void print_mesh(const Gedim::MeshMatricesDAO &mesh)
{
    std::cout << "CEll2D" << std::endl;
    for (unsigned int c = 0; c < mesh.Cell2DTotalNumber(); c++)
    {
        std::cout << c << "\n Vertices : [";
        for (unsigned int n = 0; n < mesh.Cell2DNumberVertices(c); n++)
        {
            std::cout << mesh.Cell2DVertex(c, n) << " , ";
        }
        std::cout << std::endl;

        std::cout << " Edges : [";
        for (unsigned int n = 0; n < mesh.Cell2DNumberEdges(c); n++)
        {
            std::cout << mesh.Cell2DEdge(c, n) << " , ";
        }
        std::cout << std::endl;
    }
    std::cout << "CEll3D" << std::endl;
    for (unsigned int c = 0; c < mesh.Cell3DTotalNumber(); c++)
    {
        std::cout << c << "\n Vertices : [";
        for (unsigned int n = 0; n < mesh.Cell3DNumberVertices(c); n++)
        {
            std::cout << mesh.Cell3DVertex(c, n) << " , ";
        }
        std::cout << std::endl;

        std::cout << " Edges : [";
        for (unsigned int n = 0; n < mesh.Cell3DNumberEdges(c); n++)
        {
            std::cout << mesh.Cell3DEdge(c, n) << " , ";
        }
        std::cout << std::endl;

        std::cout << " Faces : [";
        for (unsigned int n = 0; n < mesh.Cell3DNumberFaces(c); n++)
        {
            std::cout << mesh.Cell3DFace(c, n) << " , ";
        }
        std::cout << std::endl;
    }

    std::cout << "Edges neigh: " << std::endl;
    for (unsigned int c = 0; c < mesh.Cell1DTotalNumber(); c++)
    {
        std::cout << c << " : [";
        for (unsigned int n = 0; n < mesh.Cell1DNumberNeighbourCell2D(c); n++)
        {
            std::cout << mesh.Cell1DNeighbourCell2D(c, n) << " , ";
        }
        std::cout << std::endl;
    }

    std::cout << "Cell2D neigh: " << std::endl;
    for (unsigned int c = 0; c < mesh.Cell2DTotalNumber(); c++)
    {
        std::cout << c << " : [";
        for (unsigned int n = 0; n < mesh.Cell2DNumberNeighbourCell3D(c); n++)
        {
            std::cout << mesh.Cell2DNeighbourCell3D(c, n) << " , ";
        }
        std::cout << std::endl;
    }
}

TEST(TestOctaTree, TestOctaTree_GapInf)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh3DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestOctaTree/TestOctaTree_GapInf";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Gedim::GeometryUtilities::Polyhedron domain = geometry_utilities.CreateCubeWithOrigin(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::Mesh3DFromPolyhedron(domain.Vertices,
                                               domain.Edges,
                                               domain.Faces,
                                               {1, 2, 3, 4, 5, 6, 7, 8},
                                               {9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20},
                                               {21, 22, 23, 24, 25, 26},
                                               mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);
    Gedim::MeshUtilities::ComputeCell2DCell3DNeighbours(mesh);
    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::OctatreeUtilities::Octatree octatree_data;
    Gedim::OctatreeUtilities::initialize_data(geometry_utilities, mesh, octatree_data);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
    }

    {
        std::vector<unsigned int> ref_cells = {1};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref2");
    }

    {
        std::vector<unsigned int> ref_cells = {2};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref3");
    }

    {
        std::vector<unsigned int> ref_cells = {18};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref4");
    }

    {
        std::vector<unsigned int> ref_cells = {30};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref5");
    }

    {
        std::vector<unsigned int> ref_cells = {6};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref6");
    }

    Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
}

TEST(TestOctaTree, TestOctaTree_GapZero)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh3DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestOctaTree/TestOctaTree_GapZero";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Gedim::GeometryUtilities::Polyhedron domain = geometry_utilities.CreateCubeWithOrigin(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::Mesh3DFromPolyhedron(domain.Vertices,
                                               domain.Edges,
                                               domain.Faces,
                                               {1, 2, 3, 4, 5, 6, 7, 8},
                                               {9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20},
                                               {21, 22, 23, 24, 25, 26},
                                               mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);
    Gedim::MeshUtilities::ComputeCell2DCell3DNeighbours(mesh);
    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::OctatreeUtilities::Octatree octatree_data;
    Gedim::OctatreeUtilities::initialize_data(geometry_utilities, mesh, octatree_data, 0);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {1, 2};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref2");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }
}

TEST(TestOctaTree, TestOctaTree_GapZeroBig)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh3DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestOctaTree/TestOctaTree_GapZeroBig";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Gedim::GeometryUtilities::Polyhedron domain = geometry_utilities.CreateCubeWithOrigin(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::CreateParallelepipedMesh(origin,
                                                   domain.Vertices.col(1) - origin,
                                                   domain.Vertices.col(3) - origin,
                                                   domain.Vertices.col(4) - origin,
                                                   geometry_utilities.EquispaceCoordinates(5, 0.0, 1.0, true),
                                                   geometry_utilities.EquispaceCoordinates(5, 0.0, 1.0, true),
                                                   geometry_utilities.EquispaceCoordinates(5, 0.0, 1.0, true),
                                                   mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);
    Gedim::MeshUtilities::ComputeCell2DCell3DNeighbours(mesh);

    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::OctatreeUtilities::Octatree octatree_data;
    Gedim::OctatreeUtilities::initialize_data(geometry_utilities, mesh, octatree_data, 0);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);

        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }
}

TEST(TestOctaTree, TestOctaTree_GapOne)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh3DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestOctaTree/TestOctaTree_GapOne";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Gedim::GeometryUtilities::Polyhedron domain = geometry_utilities.CreateCubeWithOrigin(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::Mesh3DFromPolyhedron(domain.Vertices,
                                               domain.Edges,
                                               domain.Faces,
                                               {1, 2, 3, 4, 5, 6, 7, 8},
                                               {9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20},
                                               {21, 22, 23, 24, 25, 26},
                                               mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);
    Gedim::MeshUtilities::ComputeCell2DCell3DNeighbours(mesh);

    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::OctatreeUtilities::Octatree octatree_data;
    Gedim::OctatreeUtilities::initialize_data(geometry_utilities, mesh, octatree_data, 1);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {1, 2};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref2");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {10};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref3");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {25};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref4");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }
}

TEST(TestOctaTree, TestOctaTree_GapTwo)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh3DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestOctaTree/TestOctaTree_GapTwo";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Gedim::GeometryUtilities::Polyhedron domain = geometry_utilities.CreateCubeWithOrigin(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::Mesh3DFromPolyhedron(domain.Vertices,
                                               domain.Edges,
                                               domain.Faces,
                                               {1, 2, 3, 4, 5, 6, 7, 8},
                                               {9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20},
                                               {21, 22, 23, 24, 25, 26},
                                               mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);
    Gedim::MeshUtilities::ComputeCell2DCell3DNeighbours(mesh);

    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::OctatreeUtilities::Octatree octatree_data;
    Gedim::OctatreeUtilities::initialize_data(geometry_utilities, mesh, octatree_data, 2);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);

        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {1, 2};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref2");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {10};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref3");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {25};
        Gedim::OctatreeUtilities::octatree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, octatree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref4");
        Gedim::MeshUtilities::CheckMesh3D(check_configuration, geometry_utilities, mesh);
    }
}

} // namespace GedimUnitTesting

#endif // __TEST_OCTATREE_UTILITIES_H

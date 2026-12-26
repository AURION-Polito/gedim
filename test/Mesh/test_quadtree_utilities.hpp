#ifndef __TEST_QUADTREE_UTILITIES_H
#define __TEST_QUADTREE_UTILITIES_H

#include <gmock/gmock-matchers.h>
#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include "Eigen/Eigen"
#include "GeometryUtilities.hpp"
#include "MeshUtilities.hpp"
#include "QuadtreeUtilities.hpp"
#include "VtkMeshExporter.hpp"

using namespace testing;
using namespace std;

namespace GedimUnitTesting
{

TEST(TestQuadTree, TestQuadTree_GapInf)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh2DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestQuadTree/TestQuadTree_GapInf";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Eigen::MatrixXd domain_vertices = geometry_utilities.CreateSquare(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::Mesh2DFromPolygon(domain_vertices, {1, 2, 3, 4}, {5, 6, 7, 9}, mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);

    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::QuadtreeUtilities::Quadtree quadtree_data;
    Gedim::QuadtreeUtilities::initialize_data(geometry_utilities, mesh, quadtree_data);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);

        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {1};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref2");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {2};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref3");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {7};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref4");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {16};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref5");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {4};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref6");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {22, 3};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref7");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }
}

TEST(TestQuadTree, TestQuadTree_GapZero)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh2DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestQuadTree/TestQuadTree_GapZero";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Eigen::MatrixXd domain_vertices = geometry_utilities.CreateSquare(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::Mesh2DFromPolygon(domain_vertices, {1, 2, 3, 4}, {5, 6, 7, 9}, mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);

    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::QuadtreeUtilities::Quadtree quadtree_data;
    Gedim::QuadtreeUtilities::initialize_data(geometry_utilities, mesh, quadtree_data, 0);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);

        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {1, 2};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref2");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }
}

TEST(TestQuadTree, TestQuadTree_GapZeroBig)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh2DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestQuadTree/TestQuadTree_GapZeroBig";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Eigen::MatrixXd domain_vertices = geometry_utilities.CreateSquare(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::CreateRectangleMesh(origin,
                                              domain_vertices.col(1) - origin,
                                              domain_vertices.col(3) - origin,
                                              geometry_utilities.EquispaceCoordinates(10, 0.0, 1.0, true),
                                              geometry_utilities.EquispaceCoordinates(10, 0.0, 1.0, true),
                                              mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);

    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::QuadtreeUtilities::Quadtree quadtree_data;
    Gedim::QuadtreeUtilities::initialize_data(geometry_utilities, mesh, quadtree_data, 0);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);

        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }
}

TEST(TestQuadTree, TestQuadTree_GapOne)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh2DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestQuadTree/TestQuadTree_GapOne";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Eigen::MatrixXd domain_vertices = geometry_utilities.CreateSquare(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::Mesh2DFromPolygon(domain_vertices, {1, 2, 3, 4}, {5, 6, 7, 9}, mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);

    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::QuadtreeUtilities::Quadtree quadtree_data;
    Gedim::QuadtreeUtilities::initialize_data(geometry_utilities, mesh, quadtree_data, 1);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);

        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {1, 2};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref2");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {7};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref3");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {16};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref4");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }
}

TEST(TestQuadTree, TestQuadTree_GapTwo)
{
    const Gedim::GeometryUtilitiesConfig geometryUtilitiesConfig;
    const Gedim::GeometryUtilities geometry_utilities(geometryUtilitiesConfig);
    const Gedim::MeshUtilities::CheckMesh2DConfiguration check_configuration;

    // Export to VTK
    std::string exportFolder = "./Export/TestQuadTree/TestQuadTree_GapTwo";
    Gedim::Output::CreateFolder(exportFolder);

    const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
    const Eigen::MatrixXd domain_vertices = geometry_utilities.CreateSquare(origin, 1.0);

    Gedim::MeshMatrices mesh_data;
    Gedim::MeshMatricesDAO mesh(mesh_data);

    Gedim::MeshUtilities::Mesh2DFromPolygon(domain_vertices, {1, 2, 3, 4}, {5, 6, 7, 9}, mesh);

    Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);

    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Domain");

    Gedim::QuadtreeUtilities::Quadtree quadtree_data;
    Gedim::QuadtreeUtilities::initialize_data(geometry_utilities, mesh, quadtree_data, 2);

    {
        std::vector<unsigned int> ref_cells = {0};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);

        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref1");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {1, 2};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref2");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {7};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref3");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }

    {
        std::vector<unsigned int> ref_cells = {16};
        Gedim::QuadtreeUtilities::quadtree_refinement(geometry_utilities, ref_cells, mesh_data, mesh, quadtree_data);
        Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportFolder, "Ref4");
        Gedim::MeshUtilities::CheckMesh2D(check_configuration, geometry_utilities, mesh);
    }
}

} // namespace GedimUnitTesting

#endif // __TEST_QUADTREE_UTILITIES_H

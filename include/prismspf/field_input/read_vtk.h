// SPDX-FileCopyrightText: © 2026 PRISMS Center at the University of Michigan
// SPDX-License-Identifier: GNU Lesser General Public Version 2.1

#pragma once

#include <boost/geometry.hpp>

#include <deal.II/base/point.h>
#include <deal.II/lac/vector.h>

#include <prismspf/field_input/read_field_base.h>

#include <string>
#include <vtkCellLocator.h>
#include <vtkDataArray.h>
#include <vtkExtractCells.h>
#include <vtkGenericCell.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkUnstructuredGrid.h>
#include <vtkUnstructuredGridReader.h>
#include <vtkUnstructuredGridWriter.h>

PRISMS_PF_BEGIN_NAMESPACE

template <unsigned int dim, typename number>
class ReadUnstructuredVTK : public ReadFieldBase<dim, number>
{
public:
  /**
   * @brief Constructor
   */
  ReadUnstructuredVTK(
    const InitialConditionFile       &_ic_file,
    const SpatialDiscretization<dim> &_spatial_discretization,
    const dealii::RTree<std::pair<dealii::BoundingBox<dim>, unsigned int>> &global_rtree);

  /**
   * @brief Get the vtk output (this rank's portion only)
   */
  vtkUnstructuredGrid *
  get_output();

  /**
   * @brief Get the number of points in the entire input file
   */
  [[nodiscard]] dealii::types::global_dof_index
  get_n_points() const;

  /**
   * @brief Get the number of cells in the entire input file
   */
  [[nodiscard]] dealii::types::global_dof_index
  get_n_cells() const;

  /**
   * @brief Print the vtk file for debugging
   */
  void
  print_file() override;

  /**
   * @brief Get the names of the scalars in the vtk file.
   */
  std::vector<std::string>
  get_scalars_names();

  /**
   * @brief Get the names of the vectors in the vtk file.
   */
  std::vector<std::string>
  get_vectors_names();

  /**
   * @brief Get scalar value for a given point
   */
  number
  get_scalar_value(const dealii::Point<dim> &point,
                   const std::string        &scalar_name) override;

  /**
   * @brief Get vector value for a given point
   */
  dealii::Vector<number>
  get_vector_value(const dealii::Point<dim> &point,
                   const std::string        &vector_name) override;

private:
  inline std::vector<std::string>
  get_point_data_names(unsigned int n_components);

  inline std::string
  point_to_string(const dealii::Point<dim> &point);

  /**
   * @brief Contains this rank's portion of the mesh and point data
   */
  vtkNew<vtkUnstructuredGrid> data;

  /**
   * @brief Locator for interpolation
   */
  vtkNew<vtkCellLocator> cell_locator;

  /**
   * @brief Number of points (total, in the entire input file)
   */
  dealii::types::global_dof_index n_points;

  /**
   * @brief Number of cells (total, in the entire input file)
   */
  dealii::types::global_dof_index n_cells;

  /**
   * @brief Number of scalars in file.
   */
  unsigned int n_scalars;

  /**
   * @brief Number of vectors in file.
   */
  unsigned int n_vectors;

  /**
   * @brief Number of points in a hex cell.
   */
  const unsigned int n_points_per_hex_cell = 8;

  /**
   * @brief Number of space coordinates in a point.
   */
  const unsigned int n_space_coordinates = 3;
};

template <unsigned int dim, typename number>
ReadUnstructuredVTK<dim, number>::ReadUnstructuredVTK(
  const InitialConditionFile       &_ic_file,
  const SpatialDiscretization<dim> &_spatial_discretization,
  const dealii::RTree<std::pair<dealii::BoundingBox<dim>, unsigned int>> &global_rtree)
  : ReadFieldBase<dim, number>(_ic_file, _spatial_discretization)
{
  // Read the file only on rank 0, then use the global RTree to distribute subsets of
  // the data to each other MPI rank.
  unsigned int my_rank = dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);
  unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(MPI_COMM_WORLD);

  // Message tag for MPI communications carrying the serialized VTK data
  constexpr int message_tag = 9;

  vtkNew<vtkUnstructuredGridReader> reader;

  // Rank 0 reads the entire file
  if (my_rank == 0)
    {
      reader->SetFileName(this->ic_file.file_name.c_str());
      reader->ReadAllScalarsOn();
      reader->ReadAllVectorsOn();
      reader->ReadAllFieldsOn();
      reader->Update();

      n_points = reader->GetOutput()->GetNumberOfPoints();
      n_cells  = reader->GetOutput()->GetNumberOfCells();
    }

  // Broadcast the number of points and cells to other ranks
  n_points = dealii::Utilities::MPI::broadcast(MPI_COMM_WORLD, n_points, 0);
  n_cells  = dealii::Utilities::MPI::broadcast(MPI_COMM_WORLD, n_cells, 0);

  AssertThrow(n_points > 0 && n_cells > 0,
              dealii::ExcMessage("Failed to read "
                                 + this->ic_file.file_name
                                 + ", or the file contained no points or cells"));

#ifdef DEBUG
  std::cout << "[Rank " << my_rank << "] got n_points=" << n_points
            << " and n_cells=" << n_cells << std::endl;
#endif

  // Ensure that the simulation domain is encapsulated by the input mesh
  std::vector<double> vtk_bounds(6, 0.0);
  if (my_rank == 0)
    {
      reader->GetOutput()->GetBounds(vtk_bounds.data());
    }
  vtk_bounds = dealii::Utilities::MPI::broadcast(MPI_COMM_WORLD, vtk_bounds, 0);

  dealii::BoundingBox<dim> simulation_bounds;
  boost::geometry::convert(global_rtree.bounds(), simulation_bounds);

  for (std::size_t i = 0; i < dim; i++)
    {
      AssertThrow(vtk_bounds[2 * i] <= simulation_bounds.lower_bound(i) &&
                    vtk_bounds[(2 * i) + 1] >= simulation_bounds.upper_bound(i),
                  dealii::ExcMessage(
                    "The simulation domain is larger than the input VTK mesh."));
    }

  if (my_rank == 0)
    {
      vtkUnstructuredGrid *full_grid = reader->GetOutput();

      std::vector<vtkSmartPointer<vtkIdList>> cells_for_rank(n_ranks);
      for (auto &cell_list : cells_for_rank)
        {
          cell_list = vtkSmartPointer<vtkIdList>::New();
        }

      // Add a tolerance for points that fall exactly on edges
      const double pad = Defaults::tolerance<number> * full_grid->GetLength();

      // Track the last cell added to each rank, to prevent adding the same cell twice
      std::vector<vtkIdType> last_cell_added(n_ranks, -1);

      std::vector<std::pair<dealii::BoundingBox<dim>, unsigned int>> hits;
      double                                                         bounds[6];

      for (vtkIdType cell_id = 0; cell_id < n_cells; cell_id++)
        {
          // VTK bounds are ordered (xmin, xmax, ymin, ymax, zmin, zmax)
          full_grid->GetCellBounds(cell_id, bounds);

          dealii::Point<dim> lower;
          dealii::Point<dim> upper;
          for (unsigned int i = 0; i < dim; i++)
            {
              lower[i] = bounds[2 * i] - pad;
              upper[i] = bounds[(2 * i) + 1] + pad;
            }
          const dealii::BoundingBox<dim> cell_box(std::make_pair(lower, upper));

          hits.clear();
          global_rtree.query(boost::geometry::index::intersects(cell_box),
                             std::back_inserter(hits));

          for (const auto &[box, rank] : hits)
            {
              (void) box;
              if (last_cell_added[rank] != cell_id)
                {
                  cells_for_rank[rank]->InsertNextId(cell_id);
                  last_cell_added[rank] = cell_id;
                }
            }
        }

      // Build a sub-grid for each rank, serialize it, and send over MPI
      for (unsigned int rank = 1; rank < n_ranks; rank++)
        {
          vtkNew<vtkExtractCells> extractor;
          extractor->SetInputData(full_grid);
          extractor->SetCellList(cells_for_rank[rank]);
          extractor->Update();

          vtkNew<vtkUnstructuredGridWriter> writer;
          writer->SetInputData(extractor->GetOutput());
          writer->SetFileTypeToBinary();
          writer->WriteToOutputStringOn();
          writer->Write();
          const std::string buffer = writer->GetOutputStdString();

          // If the subset is larger than ~2GB, can't send over MPI in one go.
          // TODO (pdstaubl): Implement sending in chunks when each rank holds more than
          // 2GB
          AssertThrow(buffer.size() <= static_cast<std::size_t>(INT_MAX),
                      dealii::ExcMessage("Serialized VTK subset for rnak " +
                                         std::to_string(rank) +
                                         " exceeds the 2 GB MPI message limit"));

          const int ierr = MPI_Send(buffer.data(),
                                    static_cast<int>(buffer.size()),
                                    MPI_CHAR,
                                    static_cast<int>(rank),
                                    message_tag,
                                    MPI_COMM_WORLD);

          AssertThrowMPI(ierr);
        }

      // Rank 0 keeps its own subset
      vtkNew<vtkExtractCells> extractor;
      extractor->SetInputData(full_grid);
      extractor->SetCellList(cells_for_rank[0]);
      extractor->Update();

      data->ShallowCopy(extractor->GetOutput());
    }
  else
    {
      // Other MPI ranks wait to receive their part of the data
      MPI_Status status;
      int        ierr = MPI_Probe(0, message_tag, MPI_COMM_WORLD, &status);
      AssertThrowMPI(ierr);

      int n_bytes = 0;
      ierr        = MPI_Get_count(&status, MPI_CHAR, &n_bytes);
      AssertThrowMPI(ierr);

      std::string buffer(static_cast<std::size_t>(n_bytes), '\0');
      ierr = MPI_Recv(buffer.data(),
                      n_bytes,
                      MPI_CHAR,
                      0,
                      message_tag,
                      MPI_COMM_WORLD,
                      MPI_STATUS_IGNORE);
      AssertThrowMPI(ierr);

      vtkNew<vtkUnstructuredGridReader> string_reader;
      string_reader->ReadFromInputStringOn();
      string_reader->SetInputString(buffer);
      string_reader->ReadAllScalarsOn();
      string_reader->ReadAllVectorsOn();
      string_reader->ReadAllFieldsOn();
      string_reader->Update();

      data->ShallowCopy(string_reader->GetOutput());
    }

  n_scalars = get_scalars_names().size();
  n_vectors = get_vectors_names().size();

#ifdef DEBUG
  std::cout << "[Rank " << my_rank << "] has n_scalars=" << n_scalars
            << " and n_vectors=" << n_vectors << std::endl;
  std::cout << "[Rank " << my_rank
            << "] data->GetNumberOfPoints()=" << data->GetNumberOfPoints() << std::endl;
  std::cout << "[Rank " << my_rank
            << "] data->GetNumberOfCells()=" << data->GetNumberOfCells() << std::endl;
#endif

  cell_locator->SetDataSet(data);
  cell_locator->BuildLocator();
}

template <unsigned int dim, typename number>
inline vtkUnstructuredGrid *
ReadUnstructuredVTK<dim, number>::get_output()
{
  return data;
}

template <unsigned int dim, typename number>
inline dealii::types::global_dof_index
ReadUnstructuredVTK<dim, number>::get_n_points() const
{
  return n_points;
}

template <unsigned int dim, typename number>
inline dealii::types::global_dof_index
ReadUnstructuredVTK<dim, number>::get_n_cells() const
{
  return n_cells;
}

template <unsigned int dim, typename number>
inline void
ReadUnstructuredVTK<dim, number>::print_file()
{
  // TODO (landinjm): Should we print only on rank 0?.
  data->PrintSelf(std::cout, vtkIndent());
}

template <unsigned int dim, typename number>
inline std::vector<std::string>
ReadUnstructuredVTK<dim, number>::get_point_data_names(unsigned int n_components)
{
  // Point data fields are no longer labeled, since the reader is not stored.
  // Distinguish the fields by the number of components instead.
  std::vector<std::string> names;
  vtkPointData            *point_data = data->GetPointData();
  for (int i = 0; i < point_data->GetNumberOfArrays(); i++)
    {
      vtkDataArray *array = point_data->GetArray(i);
      if (array != nullptr && array->GetName() != nullptr &&
          array->GetNumberOfComponents() == n_components)
        {
          names.emplace_back(array->GetName());
        }
    }
  return names;
}

template <unsigned int dim, typename number>
inline std::vector<std::string>
ReadUnstructuredVTK<dim, number>::get_scalars_names()
{
  return get_point_data_names(1);
}

template <unsigned int dim, typename number>
inline std::vector<std::string>
ReadUnstructuredVTK<dim, number>::get_vectors_names()
{
  return get_point_data_names(3);
}

template <unsigned int dim, typename number>
inline std::string
ReadUnstructuredVTK<dim, number>::point_to_string(const dealii::Point<dim> &point)
{
  std::string s;
  for (unsigned int i = 0; i < dim; i++)
    {
      s += std::to_string(point[i]);
      if (i < dim - 1)
        {
          s += ", ";
        }
    }
  return s;
}

template <unsigned int dim, typename number>
inline number
ReadUnstructuredVTK<dim, number>::get_scalar_value(const dealii::Point<dim> &point,
                                                   const std::string        &scalar_name)
{
  // Check that the scalar name is in the vtk file
  auto scalars_names = get_scalars_names();
  AssertThrow(std::find(scalars_names.begin(), scalars_names.end(), scalar_name) !=
                scalars_names.end(),
              dealii::ExcMessage(
                "The provided vtk dataset does not contain a field named " +
                scalar_name));

  // Convert the dealii point to a vector
  std::vector<double> point_vector = dealii_point_to_vector<dim, double>(point);

  // Find the point id in the vtk file
  vtkPointData   *point_data = data->GetPointData();
  const vtkIdType point_id   = data->FindPoint(point_vector.data());

  // Check that point is inside the grid
  AssertThrow(point_id >= 0, dealii::ExcMessage("No matching point found in VTK grid"));

  // Check that the point is within some tolerance to know whether we have to interpolate
  // or not
  std::vector<double> point_in_dataset(n_space_coordinates);
  data->GetPoint(point_id, point_in_dataset.data());
  bool interpolate = false;
  for (unsigned int i = 0; i < dim; i++)
    {
      if (std::abs(point_in_dataset[i] - point_vector[i]) > Defaults::tolerance<number>)
        {
          interpolate = true;
          break;
        }
    }

  // Get the data array
  vtkDataArray *data_array = point_data->GetArray(scalar_name.c_str());
  AssertThrow(data_array != nullptr,
              dealii::ExcMessage(std::string("Data array not found: ") + scalar_name));

  // Get the value of the scalar at the point
  if (interpolate)
    {
      std::vector<double> pcoords(n_space_coordinates);
      std::vector<double> weights(n_points_per_hex_cell);

      int sub_id = 0;

      vtkNew<vtkGenericCell> cell;
      const vtkIdType        cell_id = cell_locator->FindCell(point_vector.data(),
                                                       Defaults::tolerance<number>,
                                                       cell,
                                                       sub_id,
                                                       pcoords.data(),
                                                       weights.data());

      AssertThrow(cell_id >= 0,
                  dealii::ExcMessage("Point not inside any cell for interpolation: " +
                                     point_to_string(point)));

      // Interpolate scalar value using weights and nodal values
      vtkIdList *point_ids          = data->GetCell(cell_id)->GetPointIds();
      number     interpolated_value = 0.0;
      for (vtkIdType id = 0; id < point_ids->GetNumberOfIds(); ++id)
        {
          const vtkIdType pt_id = point_ids->GetId(id);
          interpolated_value += weights[id] * data_array->GetComponent(pt_id, 0);
        }

      return interpolated_value;
    }

  // If we are not interpolating, we can just get the value at the point
  return data_array->GetComponent(point_id, 0);
}

template <unsigned int dim, typename number>
inline dealii::Vector<number>
ReadUnstructuredVTK<dim, number>::get_vector_value(const dealii::Point<dim> &point,
                                                   const std::string        &vector_name)
{
  // Check that the scalar name is in the vtk file
  auto vectors_names = get_vectors_names();
  AssertThrow(std::find(vectors_names.begin(), vectors_names.end(), vector_name) !=
                vectors_names.end(),
              dealii::ExcMessage(
                "The provided vtk dataset does not contain a field named " +
                vector_name));

  // Convert the dealii point to a vector
  std::vector<double> point_vector = dealii_point_to_vector<dim, double>(point);

  // Find the point id in the vtk file
  vtkPointData   *point_data = data->GetPointData();
  const vtkIdType point_id   = data->FindPoint(point_vector.data());

  // Check that point is inside the grid
  AssertThrow(point_id >= 0, dealii::ExcMessage("No matching point found in VTK grid"));

  // Check that the point is within some tolerance to know whether we have to interpolate
  // or not
  std::vector<double> point_in_dataset(n_space_coordinates);
  data->GetPoint(point_id, point_in_dataset.data());
  bool interpolate = false;
  for (unsigned int i = 0; i < dim; i++)
    {
      if (std::abs(point_in_dataset[i] - point_vector[i]) > Defaults::tolerance<number>)
        {
          interpolate = true;
          break;
        }
    }

  // Get the data array
  vtkDataArray *data_array = point_data->GetArray(vector_name.c_str());
  AssertThrow(data_array != nullptr,
              dealii::ExcMessage(std::string("Data array not found: ") + vector_name));

  // Get the value of the vector at the point
  dealii::Vector<number> vector_value(dim);

  for (int i = 0; i < dim; i++)
    {
      if (interpolate)
        {
          std::vector<double> pcoords(n_space_coordinates);
          std::vector<double> weights(n_points_per_hex_cell);

          int sub_id = 0;

          vtkNew<vtkGenericCell> cell;
          const vtkIdType        cell_id = cell_locator->FindCell(point_vector.data(),
                                                           Defaults::tolerance<number>,
                                                           cell,
                                                           sub_id,
                                                           pcoords.data(),
                                                           weights.data());

          AssertThrow(cell_id >= 0,
                      dealii::ExcMessage("Point not inside any cell for interpolation: " +
                                         point_to_string(point)));

          // Interpolate scalar value using weights and nodal values
          vtkIdList *point_ids          = data->GetCell(cell_id)->GetPointIds();
          number     interpolated_value = 0.0;
          for (vtkIdType id = 0; id < point_ids->GetNumberOfIds(); ++id)
            {
              Assert(i < data_array->GetNumberOfComponents(),
                     dealii::ExcMessage("Index out of bounds for data array components"));
              const vtkIdType pt_id = point_ids->GetId(id);
              interpolated_value += weights[id] * data_array->GetComponent(pt_id, i);
            }

          vector_value[i] = interpolated_value;
        }
      else
        {
          vector_value[i] = data_array->GetComponent(point_id, i);
        }
    }
  return vector_value;
}

PRISMS_PF_END_NAMESPACE

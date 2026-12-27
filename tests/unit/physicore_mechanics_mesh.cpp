#include "../../external/physicore-adapter/physicore_core_entity.h"
#include "../../external/physicore-adapter/physicore_implementation.h"
#include "../../mechanics/PhysiCell_mechanics_environment_interface.h"

#include <stdexcept>

namespace {

void require(bool condition)
{
	if (!condition)
		throw std::runtime_error("PhysiCore mechanics mesh test failed");
}

// The cell's position has mesh dimension, while mechanics mesh queries need three coordinates.
std::vector<double> position_3d(BioFVM::physicore_core_entity& cell, double z)
{
	const double* position = cell.position();
	return {position[0], position[1], z};
}

void check_mesh(const char* config, bool two_dimensional)
{
	BioFVM::physicore_implementation implementation;
	auto* mechanics = implementation.get_mechanics_environment();
	bool rejected = false;
	try { mechanics->get_mechanics_mesh(); }
	catch (const std::logic_error&) { rejected = true; }
	require(rejected);

	auto* diffusion = implementation.get_microenvironment();
	require(diffusion->setup_microenvironment_from_XML(config));
	const auto& diffusion_mesh = diffusion->get_mesh();
	const auto bounds = diffusion_mesh.bounding_box;
	require(diffusion->simulate_2D() == two_dimensional);

	rejected = false;
	try {
		mechanics->initialize(bounds[0], bounds[3], bounds[1], bounds[4],
			bounds[2], bounds[5], 30.5, 40, 50);
	} catch (const std::invalid_argument&) { rejected = true; }
	require(rejected);

	mechanics->initialize(bounds[0], bounds[3], bounds[1], bounds[4],
		bounds[2], bounds[5], 30, 40, 50);
	const auto& mesh = mechanics->get_mechanics_mesh();
	require(mesh.dx == 30 && mesh.dy == 40 && mesh.dz == 50);
	require(mesh.bounding_box == bounds);
	require(diffusion_mesh.dx != mesh.dx);
	require(!mesh.moore_connected_voxel_indices.empty());
	const int x_voxels = static_cast<int>(mesh.x_coordinates.size());
	mechanics->compute_velocities(0.1);
	mechanics->compute_spring_attachments(0.1);
	mechanics->update_positions(0.1);

	BioFVM::physicore_core_entity cell(implementation);
	const double z = two_dimensional ? 0.0 : bounds[2] + 35;
	require(cell.assign_position(bounds[0] + 65, bounds[1] + 45, z));
	require(cell.current_mechanics_voxel_index() == 2 + x_voxels);
	require(cell.current_mechanics_voxel_index() == mesh.nearest_voxel_index(position_3d(cell, z)));
	require(cell.get_current_voxel_index() == diffusion->nearest_voxel_index(cell.position()));
	require(cell.current_mechanics_voxel_index() != cell.get_current_voxel_index());
	require(cell.assign_position(bounds[0] + 95, bounds[1] + 85, z));
	require(cell.current_mechanics_voxel_index() == 3 + 2 * x_voxels);
	require(cell.current_mechanics_voxel_index() == mesh.nearest_voxel_index(position_3d(cell, z)));
	require(cell.get_current_voxel_index() == diffusion->nearest_voxel_index(cell.position()));

	rejected = false;
	try {
		mechanics->initialize(bounds[0], bounds[3], bounds[1], bounds[4],
			bounds[2], bounds[5], 30);
	} catch (const std::logic_error&) { rejected = true; }
	require(rejected);
}

void check_uniform_mesh()
{
	BioFVM::physicore_implementation implementation;
	auto* diffusion = implementation.get_microenvironment();
	require(diffusion->setup_microenvironment_from_XML("config/PhysiCell_settings.xml"));
	const auto bounds = diffusion->get_mesh().bounding_box;
	auto* mechanics = implementation.get_mechanics_environment();
	mechanics->initialize(bounds[0], bounds[3], bounds[1], bounds[4], bounds[2], bounds[5], 30);
	const auto& mesh = mechanics->get_mechanics_mesh();
	require(mesh.dx == 30 && mesh.dy == 30 && mesh.dz == 30);
}

}

int main()
{
	check_mesh("config/PhysiCell_settings.xml", true);
	check_mesh("sample_projects/cancer_immune/config/PhysiCell_settings.xml", false);
	check_uniform_mesh();
}

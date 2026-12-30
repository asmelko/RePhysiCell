#include "microenvironment_adapter.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

#include "../../BioFVM/BioFVM_matlab.h"
#include "../../BioFVM/BioFVM_microenvironment.h"
#include "../../core/PhysiCell_cell.h"
#include "../../core/PhysiCell_utilities.h"

namespace BioFVM {

// ============================================================================
// Setup
// ============================================================================

bool physicore_microenvironment_adapter::setup_microenvironment_from_XML(const std::string& filename)
{
	if (!cells_.empty())
		throw std::logic_error("Cannot reconfigure the PhysiCore microenvironment while agents exist");

	// There is no other way to configure this implementation, so errors are not recoverable.
	try
	{
		me = physicore::reactions_diffusion::biofvm::microenvironment::create_from_config(filename);
	}
	catch (const std::exception& e)
	{
		throw std::runtime_error("Failed to configure the PhysiCore microenvironment from " + filename + ": "
								 + e.what());
	}
	agent_data_ = &retrieve_agent_data(*me->agents);

	const auto& mesh = me->mesh;
	const double dx = mesh.voxel_shape[0];
	const double dy = mesh.voxel_shape[1];
	const double dz = mesh.voxel_shape[2];

	// As in the legacy implementation, a 2D domain is a single layer of voxels centered at z = 0.
	const double z_min = simulate_2D() ? -0.5 * dz : mesh.bounding_box_mins[2];
	const double z_max = simulate_2D() ? 0.5 * dz : mesh.bounding_box_maxs[2];

	mesh_.units = me->space_units;
	mesh_.resize(mesh.bounding_box_mins[0], mesh.bounding_box_maxs[0], mesh.bounding_box_mins[1],
				 mesh.bounding_box_maxs[1], z_min, z_max, dx, dy, dz);

	if (mesh_.voxels.size() != mesh.voxel_count())
		throw std::runtime_error("BioFVM and PhysiCore disagree on the number of voxels");

	// PhysiCore does not read initial conditions from a file, so initialize() loads them.
	pugi::xml_document config;
	if (!config.load_file(filename.c_str()))
		throw std::runtime_error("Failed to read " + filename);
	const auto initial_condition = config.child("PhysiCell_settings")
									   .child("microenvironment_setup")
									   .child("options")
									   .child("initial_condition");

	auto& options = default_microenvironment_options;
	options.initial_condition_from_file_enabled = initial_condition.attribute("enabled").as_bool();
	if (options.initial_condition_from_file_enabled)
	{
		options.initial_condition_file_type = initial_condition.attribute("type").as_string();
		options.initial_condition_file = initial_condition.child("filename").text().get();
		PhysiCell::copy_file_to_output(options.initial_condition_file);
	}

	return true;
}

void physicore_microenvironment_adapter::initialize()
{
	me->solver->initialize(*me);
	notify_agents_changed();

	if (default_microenvironment_options.initial_condition_from_file_enabled)
	{
		// As in the legacy implementation, substrates missing in the file start at zero.
		for (unsigned int i = 0; i < number_of_voxels(); ++i)
			std::fill_n(density_vector(i), number_of_densities(), 0.0);

		load_initial_conditions_from_file(*this);
	}

	me->print_info(std::cout);
}

// ============================================================================
// Configuration queries
// ============================================================================

bool physicore_microenvironment_adapter::simulate_2D() const { return me->mesh.dims == 2; }

bool physicore_microenvironment_adapter::calculate_gradients() const
{
	// Gradients are always available, see compute_all_gradient_vectors().
	return true;
}

// ============================================================================
// Metadata access
// ============================================================================

const std::string& physicore_microenvironment_adapter::get_name() const { return me->name; }

const std::string& physicore_microenvironment_adapter::get_time_units() const { return me->time_units; }

const std::string& physicore_microenvironment_adapter::get_spatial_units() const { return me->space_units; }

// ============================================================================
// Mesh access
// ============================================================================

const Cartesian_Mesh& physicore_microenvironment_adapter::get_mesh() const { return mesh_; }

unsigned int physicore_microenvironment_adapter::number_of_voxels() const
{
	return static_cast<unsigned int>(me->mesh.voxel_count());
}

// ============================================================================
// Substrates
// ============================================================================

unsigned int physicore_microenvironment_adapter::number_of_densities() const
{
	return static_cast<unsigned int>(me->substrates_count);
}

int physicore_microenvironment_adapter::find_density_index(const std::string& name) const
{
	const auto it = std::find(me->substrates_names.begin(), me->substrates_names.end(), name);
	if (it == me->substrates_names.end())
		return -1;
	return static_cast<int>(std::distance(me->substrates_names.begin(), it));
}

const std::vector<std::string>& physicore_microenvironment_adapter::get_density_names() const
{
	return me->substrates_names;
}

const std::vector<std::string>& physicore_microenvironment_adapter::get_density_units() const
{
	return me->substrates_units;
}

const double* physicore_microenvironment_adapter::get_diffusion_coefficients() const
{
	return me->diffusion_coefficients.get();
}

const double* physicore_microenvironment_adapter::get_decay_rates() const { return me->decay_rates.get(); }

std::array<physicore::index_t, 3> physicore_microenvironment_adapter::voxel_coordinates(int voxel_index) const
{
	if (voxel_index < 0 || static_cast<std::size_t>(voxel_index) >= me->mesh.voxel_count())
		throw std::out_of_range("Cannot access substrates outside of the domain");

	const auto n = static_cast<physicore::index_t>(voxel_index);
	const auto nx = me->mesh.grid_shape[0];
	const auto ny = me->mesh.grid_shape[1];
	return { n % nx, n / nx % ny, n / (nx * ny) };
}

double* physicore_microenvironment_adapter::density_vector(int n)
{
	// Substrates of one voxel are contiguous in PhysiCore.
	const auto [x, y, z] = voxel_coordinates(n);
	return &me->solver->get_substrate_density(0, x, y, z);
}

std::array<double, 3> physicore_microenvironment_adapter::get_substrate_gradient(int voxel_index,
	int substrate_index) const
{
	const auto [x, y, z] = voxel_coordinates(voxel_index);
	return me->solver->get_substrate_gradient(*me, static_cast<physicore::index_t>(substrate_index), x, y, z);
}

// ============================================================================
// Dirichlet conditions
// ============================================================================

physicore::index_t physicore_microenvironment_adapter::checked_substrate_index(int substrate_index) const
{
	if (substrate_index < 0 || static_cast<unsigned int>(substrate_index) >= number_of_densities())
		throw std::out_of_range("Cannot access Dirichlet conditions of an unknown substrate");
	return static_cast<physicore::index_t>(substrate_index);
}

void physicore_microenvironment_adapter::set_substrate_dirichlet_activation(int substrate_index, bool new_value)
{
	const auto s = checked_substrate_index(substrate_index);
	const auto dims = me->mesh.dims;

	// PhysiCore stores values only for boundaries where at least one substrate has a Dirichlet condition.
	// The other boundaries are not Dirichlet nodes, so they must not be activated.
	for (physicore::index_t d = 0; d < dims; ++d)
	{
		const char dimension = static_cast<char>('x' + d);

		if (const auto& values = me->dirichlet_min_boundary_values[d])
			me->update_dirichlet_boundary_min(dimension, s, values[s], new_value);
		if (const auto& values = me->dirichlet_max_boundary_values[d])
			me->update_dirichlet_boundary_max(dimension, s, values[s], new_value);
	}

	for (physicore::index_t i = 0; i < me->dirichlet_interior_voxels_count; ++i)
	{
		std::array<physicore::index_t, 3> voxel = { 0, 0, 0 };
		std::copy_n(&me->dirichlet_interior_voxels[i * dims], dims, voxel.begin());

		const auto value = me->dirichlet_interior_values[i * me->substrates_count + s];
		me->update_dirichlet_interior_voxel(voxel, s, value, new_value);
	}

	// Pass the changes to the solver, which may keep its own copy of the conditions.
	me->update_dirichlet_conditions();
}

bool physicore_microenvironment_adapter::get_substrate_dirichlet_activation(int substrate_index) const
{
	const auto s = checked_substrate_index(substrate_index);
	bool has_dirichlet_nodes = false;

	for (physicore::index_t d = 0; d < me->mesh.dims; ++d)
	{
		const auto& min_conditions = me->dirichlet_min_boundary_conditions[d];
		const auto& max_conditions = me->dirichlet_max_boundary_conditions[d];

		if ((min_conditions && !min_conditions[s]) || (max_conditions && !max_conditions[s]))
			return false;
		if (min_conditions || max_conditions)
			has_dirichlet_nodes = true;
	}

	for (physicore::index_t i = 0; i < me->dirichlet_interior_voxels_count; ++i)
	{
		if (!me->dirichlet_interior_conditions[i * me->substrates_count + s])
			return false;
		has_dirichlet_nodes = true;
	}

	return has_dirichlet_nodes;
}

// ============================================================================
// Simulation
// ============================================================================

void physicore_microenvironment_adapter::check_time_step(double dt) const
{
	if (std::abs(dt - me->diffusion_timestep) > 1e-9 * me->diffusion_timestep)
		throw std::invalid_argument("The PhysiCore microenvironment only supports the configured diffusion time step");
}

void physicore_microenvironment_adapter::simulate_diffusion_decay(double dt)
{
	check_time_step(dt);

	me->solver->transfer_to_device(*me);
	me->simulate_diffusion_decay();
	me->solver->transfer_to_host(*me);
}

void physicore_microenvironment_adapter::simulate_secretion_and_uptake(double dt)
{
	check_time_step(dt);

	me->solver->transfer_to_device(*me);
	if (agents_changed_.exchange(false, std::memory_order_relaxed))
		me->solver->recompute_positional_data(*me);
	me->simulate_secretion_and_uptake();
	me->solver->transfer_to_host(*me);
}

void physicore_microenvironment_adapter::compute_all_gradient_vectors()
{
	// Agents compute their gradients on demand, see physicore_core_entity::nearest_gradient().
}

// ============================================================================
// Agents
// ============================================================================

Agent_Container* physicore_microenvironment_adapter::get_agent_container() { return agent_container_; }

void physicore_microenvironment_adapter::set_agent_container(Agent_Container* container)
{
	agent_container_ = container;
}

void physicore_microenvironment_adapter::update_container()
{
#pragma omp parallel for
	for (long long i = 0; i < static_cast<long long>(cells_.size()); ++i)
		cells_[i]->update_voxel_index();
}

// ============================================================================
// I/O
// ============================================================================

void physicore_microenvironment_adapter::write_to_matlab(std::string filename)
{
	const unsigned int voxels_count = number_of_voxels();
	const unsigned int densities_count = number_of_densities();

	// x, y, z, volume, densities
	FILE* fp = write_matlab_header(3 + 1 + densities_count, voxels_count, filename, "multiscale_microenvironment");

	for (unsigned int i = 0; i < voxels_count; ++i)
	{
		const Voxel& voxel = mesh_.voxels[i];
		fwrite(voxel.center.data(), sizeof(double), 3, fp);
		fwrite(&voxel.volume, sizeof(double), 1, fp);
		fwrite(density_vector(i), sizeof(double), densities_count, fp);
	}

	fclose(fp);
}

} // namespace BioFVM

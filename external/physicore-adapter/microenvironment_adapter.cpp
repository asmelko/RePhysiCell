#include "microenvironment_adapter.h"
#include "physicore_core_entity.h"
#include "biofvm/microenvironment.h"
#include "mesh_adapter.h"
#include <stdexcept>
#include <algorithm>
#include <cmath>

namespace BioFVM {

physicore::reactions_diffusion::biofvm::microenvironment* physicore_microenvironment_adapter::get_physicore_microenvironment() {
	return me.get();
}

// ============================================================================
// Units access
// ============================================================================

const std::string& physicore_microenvironment_adapter::get_time_units() const {
	return me->time_units;
}

const std::string& physicore_microenvironment_adapter::get_spatial_units() const {
	return me->space_units;
}

// ============================================================================
// Query methods - Size information
// ============================================================================

unsigned int physicore_microenvironment_adapter::number_of_densities() const {
	return static_cast<unsigned int>(me->substrates_count);
}

unsigned int physicore_microenvironment_adapter::number_of_voxels() const {
	return static_cast<unsigned int>(me->mesh.voxel_count());
}

unsigned int physicore_microenvironment_adapter::number_of_voxel_faces() const {
	// Physicore doesn't use voxel faces
	return 0;
}

// ============================================================================
// Substrate/Density management
// ============================================================================

int physicore_microenvironment_adapter::find_density_index(const std::string& name) const {
	auto it = std::find(me->substrates_names.begin(), me->substrates_names.end(), name);
	if (it != me->substrates_names.end()) {
		return static_cast<int>(std::distance(me->substrates_names.begin(), it));
	}
	return -1;
}

// ============================================================================
// Voxel/Position access
// ============================================================================

int physicore_microenvironment_adapter::voxel_index(int i, int j, int k) const {
	return static_cast<int>(me->mesh.linearize(
		static_cast<physicore::index_t>(i),
		static_cast<physicore::index_t>(j),
		static_cast<physicore::index_t>(k)
	));
}

std::vector<unsigned int> physicore_microenvironment_adapter::cartesian_indices(int n) const {
	const auto& grid = me->mesh.grid_shape;
	std::vector<unsigned int> indices(3);
	
	size_t idx = static_cast<size_t>(n);
	indices[2] = static_cast<unsigned int>(idx / (grid[0] * grid[1]));
	idx %= (grid[0] * grid[1]);
	indices[1] = static_cast<unsigned int>(idx / grid[0]);
	indices[0] = static_cast<unsigned int>(idx % grid[0]);
	
	return indices;
}

int physicore_microenvironment_adapter::nearest_voxel_index(const std::vector<double>& position) const {	
	return nearest_voxel_index(position.data());
}

int physicore_microenvironment_adapter::nearest_voxel_index(const double* position) const {
	auto voxel_pos = me->mesh.voxel_position(std::span(position, me->mesh.dims));
	return static_cast<int>(me->mesh.linearize(voxel_pos[0], voxel_pos[1], voxel_pos[2]));
}

std::vector<unsigned int> physicore_microenvironment_adapter::nearest_cartesian_indices(
	const std::vector<double>& position) const 
{
	int idx = nearest_voxel_index(position);
	return cartesian_indices(idx);
}

std::vector<unsigned int> physicore_microenvironment_adapter::nearest_cartesian_indices(const double* position) const {
	return cartesian_indices(nearest_voxel_index(position));
}

Voxel& physicore_microenvironment_adapter::voxels(int voxel_index) {
	return mesh_wrapper->voxels[voxel_index];
}

const Voxel& physicore_microenvironment_adapter::voxels(int voxel_index) const {
	return mesh_wrapper->voxels[voxel_index];
}

Voxel& physicore_microenvironment_adapter::nearest_voxel(const std::vector<double>& position) {
	int idx = nearest_voxel_index(position);
	return voxels(idx);
}

Voxel& physicore_microenvironment_adapter::nearest_voxel(const double* position) {
	return voxels(nearest_voxel_index(position));
}

// ============================================================================
// Density vector access
// ============================================================================

double* physicore_microenvironment_adapter::density_vector(int n) {
	auto indices = cartesian_indices(n);
    return &me->solver->get_substrate_density(0, indices[0], indices[1], indices[2]);
}

double* physicore_microenvironment_adapter::density_vector(int i, int j) {
    return &me->solver->get_substrate_density(0, i, j, 0);
}

double* physicore_microenvironment_adapter::density_vector(int i, int j, int k) {
    return &me->solver->get_substrate_density(0, i, j, k);
}

double* physicore_microenvironment_adapter::nearest_density_vector(const std::vector<double>& position) {
	return nearest_density_vector(position.data());
}

double* physicore_microenvironment_adapter::nearest_density_vector(const double* position) {
	return density_vector(nearest_voxel_index(position));
}

double* physicore_microenvironment_adapter::nearest_density_vector(int voxel_index) {
	return density_vector(voxel_index);
}

// ============================================================================
// Gradient computation and access
// ============================================================================
void physicore_microenvironment_adapter::compute_all_gradient_vectors() 
{
	me->solver->recompute_positional_data(*me);
}

void physicore_microenvironment_adapter::reset_all_gradient_vectors() { }

std::vector<std::vector<double>>& physicore_microenvironment_adapter::gradient_vector(int n) {
	throw std::runtime_error("Gradient vector access by linear index is not supported. Use BasicAgent::nearest_gradient.");
}

std::vector<std::vector<double>>& physicore_microenvironment_adapter::gradient_vector(int i, int j) {
	throw std::runtime_error("Gradient vector access by linear index is not supported. Use BasicAgent::nearest_gradient.");
}

std::vector<std::vector<double>>& physicore_microenvironment_adapter::gradient_vector(int i, int j, int k) {
	throw std::runtime_error("Gradient vector access by linear index is not supported. Use BasicAgent::nearest_gradient.");
}

std::vector<std::vector<double>>& physicore_microenvironment_adapter::nearest_gradient_vector(
	const std::vector<double>& position) 
{
	throw std::runtime_error("Gradient vector access by linear index is not supported. Use BasicAgent::nearest_gradient.");
}

std::vector<std::vector<double>>& physicore_microenvironment_adapter::nearest_gradient_vector(const double* position) {
	return gradient_vector(nearest_voxel_index(position));
}

// ============================================================================
// Simulation methods
// ============================================================================

void physicore_microenvironment_adapter::simulate_time_step(double dt) {
	if (std::abs(dt - me->diffusion_timestep) > 1e-9 * me->diffusion_timestep)
		throw std::invalid_argument("PhysiCore diffusion uses its configured timestep");
	me->solver->transfer_to_device(*me);
	me->solver->solve(*me, 1);
	me->solver->transfer_to_host(*me);
}

void physicore_microenvironment_adapter::update_container() {
	for (auto* cell : cells_)
		if (auto* entity = dynamic_cast<physicore_core_entity*>(cell->get_core_entity()))
			entity->update_voxel_index();
}

void physicore_microenvironment_adapter::simulate_diffusion_decay(double dt) {
	// Physicore handles bulk sources via bulk_fnc during solve
	// This is a no-op since it's integrated into the solver
}

void physicore_microenvironment_adapter::simulate_bulk_sources_and_sinks(double dt) {
	// Physicore handles bulk sources via bulk_fnc during solve
	// This is a no-op since it's integrated into the solver
}

void physicore_microenvironment_adapter::simulate_cell_sources_and_sinks(double dt) {
	// Physicore handles cell sources via agent container during solve
	// This is a no-op since it's integrated into the solver
}

void physicore_microenvironment_adapter::set_substrate_dirichlet_activation(int substrate_index, bool new_value) {
	throw std::runtime_error("Deprecated function. Use set_substrate_dirichlet_activation with voxel index.");
}

void physicore_microenvironment_adapter::set_substrate_dirichlet_activation(int substrate_index, int index, bool new_value) {
	auto indices = cartesian_indices(index);
    auto value = get_substrate_dirichlet_value(substrate_index, index);
    me->update_dirichlet_interior_voxel({indices[0], indices[1], indices[2]}, substrate_index, value, new_value);
    mesh_wrapper->update_dirichlet_flags(*me);
    me->update_dirichlet_conditions();
}

void physicore_microenvironment_adapter::set_substrate_dirichlet_activation(int index, std::vector<bool>& new_value) {
	throw std::runtime_error("set_substrate_dirichlet_activation: physicore microenvironment is immutable after construction. "
	                         "Rebuild using create_from_config() to modify Dirichlet conditions.");
}

bool physicore_microenvironment_adapter::get_substrate_dirichlet_activation(int substrate_index) const {
	throw std::runtime_error("Deprecated function. Use get_substrate_dirichlet_activation with voxel index.");
}

bool physicore_microenvironment_adapter::get_substrate_dirichlet_activation(int substrate_index, int index) const {
	// Check if specific voxel has Dirichlet condition for this substrate
    auto indices = cartesian_indices(index);
	// Search interior Dirichlet nodes
	for (size_t i = 0; i < me->dirichlet_interior_voxels_count; ++i) {
        if (me->mesh.dims >= 1 && me->dirichlet_interior_voxels[i * me->mesh.dims + 1] != indices[0]) continue;
        if (me->mesh.dims >= 2 && me->dirichlet_interior_voxels[i * me->mesh.dims + 2] != indices[1]) continue;
        if (me->mesh.dims >= 3 && me->dirichlet_interior_voxels[i * me->mesh.dims + 3] != indices[2]) continue;
		
        size_t offset = i * me->substrates_count + substrate_index;
        return me->dirichlet_interior_conditions && me->dirichlet_interior_conditions[offset];
	}
	
	return false;
}

double physicore_microenvironment_adapter::get_substrate_dirichlet_value(int substrate_index, int index) const {
	// Search interior Dirichlet nodes
    auto indices = cartesian_indices(index);

	for (size_t i = 0; i < me->dirichlet_interior_voxels_count; ++i) {
        if (me->mesh.dims >= 1 && me->dirichlet_interior_voxels[i * me->mesh.dims + 1] != indices[0]) continue;
        if (me->mesh.dims >= 2 && me->dirichlet_interior_voxels[i * me->mesh.dims + 2] != indices[1]) continue;
        if (me->mesh.dims >= 3 && me->dirichlet_interior_voxels[i * me->mesh.dims + 3] != indices[2]) continue;

        size_t offset = i * me->substrates_count + substrate_index;
        if (me->dirichlet_interior_values) {
            return me->dirichlet_interior_values[offset];
        }
	}
	
	return 0.0;
}

bool& physicore_microenvironment_adapter::is_dirichlet_node(int voxel_index) {
	return mesh_wrapper->voxels[voxel_index].is_Dirichlet;
}

// ============================================================================
// Mesh access
// ============================================================================

const Cartesian_Mesh& physicore_microenvironment_adapter::get_mesh() const {
	return *mesh_wrapper;
}

// ============================================================================
// Agent container access
// ============================================================================

Agent_Container* physicore_microenvironment_adapter::get_agent_container() {
	return agent_wrapper.get();
}

const Agent_Container* physicore_microenvironment_adapter::get_agent_container() const {
	return agent_wrapper.get();
}

void physicore_microenvironment_adapter::set_agent_container(Agent_Container* container) {
	agent_wrapper.reset(container);
}

// ============================================================================
// Metadata access
// ============================================================================

const std::vector<std::string>& physicore_microenvironment_adapter::get_density_names() const {
	return me->substrates_names;
}

const std::vector<std::string>& physicore_microenvironment_adapter::get_density_units() const {
	return me->substrates_units;
}

const double* physicore_microenvironment_adapter::get_diffusion_coefficients() const {
	return me->diffusion_coefficients.get();
}

const double* physicore_microenvironment_adapter::get_decay_rates() const {
	return me->decay_rates.get();
}

// ============================================================================
// Name access
// ============================================================================

const std::string& physicore_microenvironment_adapter::get_name() const {
	return me->name;
}

// ============================================================================
// Display and I/O
// ============================================================================

void physicore_microenvironment_adapter::display_information(std::ostream& os) const {
	me->print_info(os);
}

void physicore_microenvironment_adapter::write_to_matlab(std::string filename) {
	
    int number_of_data_entries = mesh_wrapper->voxels.size();
	int size_of_each_datum = 3 + 1 + number_of_densities() ; // x,y,z, volume, densities

	FILE* fp = write_matlab_header( size_of_each_datum, number_of_data_entries,  filename, "multiscale_microenvironment" );  

	// storing data as cols 
	for( int i=0; i < number_of_data_entries ; i++ )
	{
		fwrite( (char*) &( mesh_wrapper->voxels[i].center[0] ) , sizeof(double) , 1 , fp ); 
		fwrite( (char*) &( mesh_wrapper->voxels[i].center[1] ) , sizeof(double) , 1 , fp );   
		fwrite( (char*) &( mesh_wrapper->voxels[i].center[2] ) , sizeof(double) , 1 , fp ); 
		fwrite( (char*) &( mesh_wrapper->voxels[i].volume ) , sizeof(double) , 1 , fp ); 

		// densities  

		for( unsigned int j=0 ; j < number_of_densities() ; j++)
		{ fwrite( (char*) &( density_vector(i)[j] ) , sizeof(double) , 1 , fp ); }
	}

	fclose( fp ); 
	return;
}

// ============================================================================
// Configuration query methods
// ============================================================================

bool physicore_microenvironment_adapter::simulate_2D() const {
	return me->mesh.dims == 2;
}

bool physicore_microenvironment_adapter::calculate_gradients() const {
	return true;
}

bool physicore_microenvironment_adapter::setup_microenvironment_from_XML(const std::string& filename) {
	if (!cells_.empty())
		throw std::logic_error("Cannot reconfigure the PhysiCore microenvironment while agents exist");
    try {
		me = physicore::reactions_diffusion::biofvm::microenvironment::create_from_config(filename);
    } catch (const std::exception& e) {
		std::cerr << "Failed to configure PhysiCore microenvironment: " << e.what() << std::endl;
        return false;
    }

	mesh_wrapper = std::make_unique<physicore_mesh_wrapper>(me->mesh);
	mesh_wrapper->update_dirichlet_flags(*me);
	
	if (me->agents) {
		agent_wrapper = std::make_unique<Agent_Container>();
	}

    return true;
}

void physicore_microenvironment_adapter::initialize() {
	me->solver->initialize(*me);

	me->print_info(std::cout);
}

} // namespace BioFVM

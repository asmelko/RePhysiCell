#ifndef __physicore_microenvironment_adapter_h__
#define __physicore_microenvironment_adapter_h__

#include <biofvm/microenvironment.h>
#include <common/generic_agent_solver.h>

#include <array>
#include <atomic>
#include <memory>
#include <string>
#include <vector>

#include "../../BioFVM/BioFVM_microenvironment_interface.h"

namespace PhysiCell {
class Cell;
}

namespace BioFVM {

/**
 * @brief Adapter implementing BioFVM::Microenvironment_Interface using the PhysiCore backend.
 *
 * PhysiCore builds its microenvironment from the configuration file; substrates and mesh cannot
 * be changed afterwards. Existing Dirichlet conditions can only be switched on and off.
 */
class physicore_microenvironment_adapter
	: public Microenvironment_Interface,
	  private physicore::generic_agent_solver<physicore::reactions_diffusion::biofvm::agent>
{
	std::unique_ptr<physicore::reactions_diffusion::biofvm::microenvironment> me;

	// Owned by the PhysiCore agent container
	physicore::reactions_diffusion::biofvm::agent_data* agent_data_ = nullptr;

	// BioFVM view of the PhysiCore mesh
	Cartesian_Mesh mesh_;

	// Not owned, as in the legacy microenvironment
	Agent_Container* agent_container_ = nullptr;

	// Cells are owned and registered by physicore_implementation.
	std::vector<PhysiCell::Cell*>& cells_;

	// The solver caches data derived from the agents (voxels, rates, volumes and their count).
	// It has to recompute them whenever any of these change.
	std::atomic<bool> agents_changed_ = true;

	// Throws if the voxel is outside of the domain.
	std::array<physicore::index_t, 3> voxel_coordinates(int voxel_index) const;

	// Throws if there is no such substrate.
	physicore::index_t checked_substrate_index(int substrate_index) const;

	// Throws if dt is not the configured diffusion time step.
	void check_time_step(double dt) const;

public:
	explicit physicore_microenvironment_adapter(std::vector<PhysiCell::Cell*>& cells) : cells_(cells) {}

	/** @brief Return the PhysiCore microenvironment, or nullptr before it is configured. */
	physicore::reactions_diffusion::biofvm::microenvironment* get_physicore_microenvironment() { return me.get(); }

	/** @brief Return the arrays with the data of all PhysiCore agents. Requires a configured microenvironment. */
	physicore::reactions_diffusion::biofvm::agent_data& get_agent_data() { return *agent_data_; }

	/** @brief Make the next secretion and uptake use the current agent data. Can be called concurrently. */
	void notify_agents_changed()
	{
		if (!agents_changed_.load(std::memory_order_relaxed))
			agents_changed_.store(true, std::memory_order_relaxed);
	}

	/** @brief Compute the gradient of a substrate in the given voxel. */
	std::array<double, 3> get_substrate_gradient(int voxel_index, int substrate_index) const;

	// Setup
	bool setup_microenvironment_from_XML(const std::string& filename) override;
	void initialize() override;

	// Configuration queries
	bool simulate_2D() const override;
	bool calculate_gradients() const override;

	// Metadata access
	const std::string& get_name() const override;
	const std::string& get_time_units() const override;
	const std::string& get_spatial_units() const override;

	// Mesh access
	const Cartesian_Mesh& get_mesh() const override;
	unsigned int number_of_voxels() const override;

	// Substrates
	unsigned int number_of_densities() const override;
	int find_density_index(const std::string& name) const override;
	const std::vector<std::string>& get_density_names() const override;
	const std::vector<std::string>& get_density_units() const override;
	const double* get_diffusion_coefficients() const override;
	const double* get_decay_rates() const override;
	double* density_vector(int n) override;

	// Dirichlet conditions
	void set_substrate_dirichlet_activation(int substrate_index, bool new_value) override;
	bool get_substrate_dirichlet_activation(int substrate_index) const override;

	// Simulation
	void simulate_diffusion_decay(double dt) override;
	void simulate_secretion_and_uptake(double dt) override;
	void compute_all_gradient_vectors() override;

	// Agents
	Agent_Container* get_agent_container() override;
	void set_agent_container(Agent_Container* container) override;
	void update_container() override;

	// I/O
	void write_to_matlab(std::string filename) override;
};

} // namespace BioFVM

#endif // __physicore_microenvironment_adapter_h__

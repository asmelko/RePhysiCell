#ifndef __physicore_core_entity_h__
#define __physicore_core_entity_h__

#include <biofvm/agent_data.h>

#include <vector>

#include "../../core_interface/PhysiCell_core_entity_interface.h"

namespace BioFVM {

class physicore_microenvironment_adapter;

/**
 * @brief Core entity backed by an agent of the PhysiCore microenvironment.
 *
 * PhysiCore keeps the data of all agents in shared arrays, so pointers and views returned
 * from here are invalidated when any entity is created or destroyed.
 *
 * The entity indexes these arrays directly, because the virtual calls of the PhysiCore agent
 * are slow for data read as often as the position.
 */
class physicore_core_entity final : public PhysiCell::CoreEntity
{
	physicore_microenvironment_adapter& microenvironment_;

	// Shared arrays with the data of all agents
	physicore::reactions_diffusion::biofvm::agent_data& data_;

	// Refers to the index inside the PhysiCore agent, which PhysiCore updates when it moves the agent data.
	const physicore::index_t& agent_index_;

	int ID_;
	int index_ = 0;
	bool is_active_ = true;
	int voxel_index_ = -1;
	std::vector<std::vector<double>> gradients_;

	// Values of this agent in an array storing one value per substrate for each agent
	double* substrate_values(std::vector<physicore::real_t>& values)
	{
		return values.data() + agent_index_ * data_.substrate_count;
	}

	// The solver must skip agents without a voxel.
	void sync_agent_activity();

public:
	explicit physicore_core_entity(physicore_microenvironment_adapter& microenvironment);
	~physicore_core_entity() override;
	physicore_core_entity(const physicore_core_entity&) = delete;
	physicore_core_entity& operator=(const physicore_core_entity&) = delete;

	Vector_View position() override
	{
		auto& base_data = data_.base_data;
		return { base_data.positions.data() + agent_index_ * base_data.dims, static_cast<int>(base_data.dims) };
	}

	void set_total_volume(double volume) override;
	void update_voxel_index() override;
	void release_internalized_substrates() override;
	void set_internal_uptake_constants(double dt) override;
	void register_microenvironment(Microenvironment_Interface* microenvironment) override;
	Microenvironment_Interface* get_microenvironment_interface() override;

	int& ID() override { return ID_; }
	int& index() override { return index_; }
	bool is_active() override { return is_active_; }
	void set_is_active(bool value) override;

	double* secretion_rates() override { return substrate_values(data_.secretion_rates); }
	double* saturation_densities() override { return substrate_values(data_.saturation_densities); }
	double* uptake_rates() override { return substrate_values(data_.uptake_rates); }
	double* net_export_rates() override { return substrate_values(data_.net_export_rates); }
	double* internalized_total_substrates() override { return substrate_values(data_.internalized_substrates); }
	double* fraction_released_at_death() override { return substrate_values(data_.fraction_released_at_death); }
	double* fraction_transferred_when_ingested() override
	{
		return substrate_values(data_.fraction_transferred_when_ingested);
	}

	void simulate_secretion_and_uptake(double dt) override;
	int get_current_voxel_index() override { return voxel_index_; }
	double* nearest_density_vector() override;
	std::vector<double>& nearest_gradient(int substrate_index) override;
};

} // namespace BioFVM

#endif // __physicore_core_entity_h__

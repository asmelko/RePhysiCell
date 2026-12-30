#ifndef __physicore_core_entity_h__
#define __physicore_core_entity_h__

#include <biofvm/agent_interface.h>

#include <memory>
#include <vector>

#include "../../core_interface/PhysiCell_core_entity_interface.h"

namespace BioFVM {

class physicore_microenvironment_adapter;

/**
 * @brief Core entity backed by an agent of the PhysiCore microenvironment.
 *
 * PhysiCore keeps the data of all agents in shared arrays, so pointers and views returned
 * from here are invalidated when any entity is created or destroyed.
 */
class physicore_core_entity : public PhysiCell::CoreEntity
{
	physicore_microenvironment_adapter& microenvironment_;
	// Owned by the PhysiCore agent container
	physicore::reactions_diffusion::biofvm::agent_interface* agent_;

	int ID_;
	int index_ = 0;
	bool is_active_ = true;
	int voxel_index_ = -1;
	std::vector<std::vector<double>> gradients_;

	// The solver must skip agents without a voxel.
	void sync_agent_activity();

public:
	explicit physicore_core_entity(physicore_microenvironment_adapter& microenvironment);
	~physicore_core_entity() override;
	physicore_core_entity(const physicore_core_entity&) = delete;
	physicore_core_entity& operator=(const physicore_core_entity&) = delete;

	Vector_View position() override;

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

	double* secretion_rates() override { return agent_->secretion_rates().data(); }
	double* saturation_densities() override { return agent_->saturation_densities().data(); }
	double* uptake_rates() override { return agent_->uptake_rates().data(); }
	double* net_export_rates() override { return agent_->net_export_rates().data(); }
	double* internalized_total_substrates() override { return agent_->internalized_substrates().data(); }
	double* fraction_released_at_death() override { return agent_->fraction_released_at_death().data(); }
	double* fraction_transferred_when_ingested() override
	{
		return agent_->fraction_transferred_when_ingested().data();
	}

	void simulate_secretion_and_uptake(double dt) override;
	int get_current_voxel_index() override { return voxel_index_; }
	double* nearest_density_vector() override;
	std::vector<double>& nearest_gradient(int substrate_index) override;
};

} // namespace BioFVM

#endif // __physicore_core_entity_h__

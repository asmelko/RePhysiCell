#ifndef __PhysiCell_main_core_entity_h__
#define __PhysiCell_main_core_entity_h__

#include <memory>
#include <vector>

#include "../core_interface/PhysiCell_core_entity_interface.h"
#include "../BioFVM/BioFVM_basic_agent.h"

namespace PhysiCell {

/**
 * @brief Core entity of the legacy implementation.
 *
 * Owns the position storage together with a legacy BioFVM::Basic_Agent, which reads
 * and writes the position held here.
 * Every interface method is forwarded to the agent.
 */
class MainCoreEntity : public CoreEntity
{
	std::vector<double> position_ = {0.0, 0.0, 0.0};
	std::unique_ptr<BioFVM::Basic_Agent> basic_agent_;

public:
	MainCoreEntity();
	~MainCoreEntity() override;

	double* position() override
	{ return position_.data(); }

	/** @brief Position storage; retain at least three coordinates for the entity's lifetime. */
	std::vector<double>& position_vector()
	{ return position_; }

	BioFVM::Basic_Agent* get_basic_agent()
	{ return basic_agent_.get(); }

	// ---- BioFVM::Basic_Agent_Interface ---------------------------------------

	double& get_total_volume() override
	{ return basic_agent_->get_total_volume(); }

	void set_total_volume(double a0) override
	{ basic_agent_->set_total_volume(a0); }

	void update_voxel_index() override
	{ basic_agent_->update_voxel_index(); }

	void release_internalized_substrates() override
	{ basic_agent_->release_internalized_substrates(); }

	void set_internal_uptake_constants(double dt) override
	{ basic_agent_->set_internal_uptake_constants(dt); }

	void register_microenvironment(BioFVM::Microenvironment_Interface* a0) override
	{ basic_agent_->register_microenvironment(a0); }

	BioFVM::Microenvironment_Interface* get_microenvironment_interface() override
	{ return basic_agent_->get_microenvironment_interface(); }

	int& ID() override
	{ return basic_agent_->ID(); }

	int& index() override
	{ return basic_agent_->index(); }

	bool& is_active() override
	{ return basic_agent_->is_active(); }

	double* secretion_rates() override
	{ return basic_agent_->secretion_rates(); }

	double* saturation_densities() override
	{ return basic_agent_->saturation_densities(); }

	double* uptake_rates() override
	{ return basic_agent_->uptake_rates(); }

	double* net_export_rates() override
	{ return basic_agent_->net_export_rates(); }

	double* internalized_total_substrates() override
	{ return basic_agent_->internalized_total_substrates(); }

	double* fraction_released_at_death() override
	{ return basic_agent_->fraction_released_at_death(); }

	double* fraction_transferred_when_ingested() override
	{ return basic_agent_->fraction_transferred_when_ingested(); }

	void simulate_secretion_and_uptake(double dt) override
	{ basic_agent_->simulate_secretion_and_uptake(dt); }

	int get_current_voxel_index() override
	{ return basic_agent_->get_current_voxel_index(); }

	double* nearest_density_vector() override
	{ return basic_agent_->nearest_density_vector(); }

	std::vector<double>& nearest_gradient(int substrate_index) override
	{ return basic_agent_->nearest_gradient(substrate_index); }

	std::vector<std::vector<double>>& nearest_gradient_vector() override
	{ return basic_agent_->nearest_gradient_vector(); }
};

} // namespace PhysiCell

#endif // __PhysiCell_main_core_entity_h__

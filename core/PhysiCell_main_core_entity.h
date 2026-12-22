#ifndef __PhysiCell_main_core_entity_h__
#define __PhysiCell_main_core_entity_h__

#include <memory>
#include <vector>

#include "../core_interface/PhysiCell_core_entity_interface.h"
#include "../BioFVM/BioFVM_basic_agent.h"
#include "../mechanics/PhysiCell_mechanics_agent.h"

namespace PhysiCell {

class Cell;

/**
 * @brief Core entity of the legacy implementation.
 *
 * Owns the position storage together with a legacy BioFVM::Basic_Agent and a legacy
 * Mechanics_Agent, both of which read and write the position held here.
 * Every interface method is forwarded to the respective agent.
 */
class MainCoreEntity : public CoreEntity
{
	std::vector<double> position_ = {0.0, 0.0, 0.0};
	std::unique_ptr<BioFVM::Basic_Agent> basic_agent_;
	std::unique_ptr<Mechanics_Agent> mechanics_agent_;

protected:
	/** Derived constructors must install an agent before using mechanics or completing construction. */
	struct DeferMechanicsInitialization {};
	explicit MainCoreEntity(DeferMechanicsInitialization);

public:
	explicit MainCoreEntity(Cell* pCell);
	~MainCoreEntity() override;

	double* position() override
	{ return position_.data(); }

	/** @brief Position storage; retain at least three coordinates for the entity's lifetime. */
	std::vector<double>& position_vector()
	{ return position_; }

	BioFVM::Basic_Agent* get_basic_agent()
	{ return basic_agent_.get(); }

	Mechanics_Agent* get_mechanics_agent()
	{ return mechanics_agent_.get(); }

	Mechanics_Agent_Interface* get_mechanics_implementation() override;

	void set_mechanics_agent(std::unique_ptr<Mechanics_Agent> mechanics_agent);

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

	bool is_active() override
	{ return basic_agent_->is_active(); }

	void set_is_active(bool value) override
	{ basic_agent_->set_is_active(value); }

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

	// ---- Mechanics_Agent_Interface -------------------------------------------

	int type() override
	{ return mechanics_agent_->type(); }

	void set_type(int value) override
	{ mechanics_agent_->set_type(value); }

	double* velocity() override
	{ return mechanics_agent_->velocity(); }

	double& radius() override
	{ return mechanics_agent_->radius(); }

	bool is_movable() override
	{ return mechanics_agent_->is_movable(); }

	void set_is_movable(bool value) override
	{ mechanics_agent_->set_is_movable(value); }

	bool& is_out_of_domain() override
	{ return mechanics_agent_->is_out_of_domain(); }

	std::vector<CoreEntityPIMPL*>& neighbors() override
	{ return mechanics_agent_->neighbors(); }

	double& cell_BM_adhesion_strength() override
	{ return mechanics_agent_->cell_BM_adhesion_strength(); }

	double& cell_BM_repulsion_strength() override
	{ return mechanics_agent_->cell_BM_repulsion_strength(); }

	bool is_motile() override
	{ return mechanics_agent_->is_motile(); }

	void set_is_motile(bool value) override
	{ mechanics_agent_->set_is_motile(value); }

	double& persistence_time() override
	{ return mechanics_agent_->persistence_time(); }

	double& migration_speed() override
	{ return mechanics_agent_->migration_speed(); }

	double* migration_bias_direction() override
	{ return mechanics_agent_->migration_bias_direction(); }

	double& migration_bias() override
	{ return mechanics_agent_->migration_bias(); }

	double* motility_vector() override
	{ return mechanics_agent_->motility_vector(); }

	bool restrict_to_2d() override
	{ return mechanics_agent_->restrict_to_2d(); }

	void set_restrict_to_2d(bool value) override
	{ mechanics_agent_->set_restrict_to_2d(value); }

	int chemotaxis_index() override
	{ return mechanics_agent_->chemotaxis_index(); }

	void set_chemotaxis_index(int value) override
	{ mechanics_agent_->set_chemotaxis_index(value); }

	int chemotaxis_direction() override
	{ return mechanics_agent_->chemotaxis_direction(); }

	void set_chemotaxis_direction(int value) override
	{ mechanics_agent_->set_chemotaxis_direction(value); }

	double* chemotactic_sensitivities() override
	{ return mechanics_agent_->chemotactic_sensitivities(); }

	double& cell_cell_adhesion_strength() override
	{ return mechanics_agent_->cell_cell_adhesion_strength(); }

	double& cell_cell_repulsion_strength() override
	{ return mechanics_agent_->cell_cell_repulsion_strength(); }

	double* cell_adhesion_affinities() override
	{ return mechanics_agent_->cell_adhesion_affinities(); }

	double& relative_maximum_adhesion_distance() override
	{ return mechanics_agent_->relative_maximum_adhesion_distance(); }

	int maximum_number_of_attachments() override
	{ return mechanics_agent_->maximum_number_of_attachments(); }

	void set_maximum_number_of_attachments(int value) override
	{ mechanics_agent_->set_maximum_number_of_attachments(value); }

	double& attachment_elastic_constant() override
	{ return mechanics_agent_->attachment_elastic_constant(); }

	double& attachment_rate() override
	{ return mechanics_agent_->attachment_rate(); }

	double& detachment_rate() override
	{ return mechanics_agent_->detachment_rate(); }

	double& simple_pressure() override
	{ return mechanics_agent_->simple_pressure(); }

	double* previous_velocity() override
	{ return mechanics_agent_->previous_velocity(); }

	std::vector<std::pair<CoreEntityPIMPL*, bool>>& springs() override
	{ return mechanics_agent_->springs(); }

	double& relative_maximum_attachment_distance() override
	{ return mechanics_agent_->relative_maximum_attachment_distance(); }

	double& relative_detachment_distance() override
	{ return mechanics_agent_->relative_detachment_distance(); }

	double& maximum_attachment_rate() override
	{ return mechanics_agent_->maximum_attachment_rate(); }

	void update_max_cell_interaction_distance_in_voxel() override
	{ mechanics_agent_->update_max_cell_interaction_distance_in_voxel(); }

	void remove_self_from_all_neighbors() override
	{ mechanics_agent_->remove_self_from_all_neighbors(); }

	void remove_all_spring_attachments() override
	{ mechanics_agent_->remove_all_spring_attachments(); }

	void update_voxel_in_container() override
	{ mechanics_agent_->update_voxel_in_container(); }

	bool assign_position(double x, double y, double z) override
	{ return mechanics_agent_->assign_position(x, y, z); }

	bool assign_position(const std::vector<double>& new_position) override
	{ return mechanics_agent_->assign_position(new_position); }
};

} // namespace PhysiCell

#endif // __PhysiCell_main_core_entity_h__

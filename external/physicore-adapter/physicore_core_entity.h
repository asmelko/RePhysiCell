#ifndef PHYSICORE_CORE_ENTITY_H
#define PHYSICORE_CORE_ENTITY_H

#include "../../core_interface/PhysiCell_core_entity_interface.h"
#include "physicore_agent.h"

#include <array>
#include <cstddef>

namespace BioFVM {

class physicore_implementation;
class physicore_microenvironment_adapter;

class physicore_core_entity : public PhysiCell::CoreEntity
{
	// type_ keeps the PhysiCell type id; PhysiCore stores a cell-definition index, set by set_type().
	physicore_implementation& implementation_;
	physicore_microenvironment_adapter& microenvironment_;
	physicore_agent* agent_;
	static int ID_counter_;
	int ID_;
	int index_ = 0;
	int cached_voxel_index_ = -1;
	std::vector<std::vector<double>> gradient_cache_;
	std::array<double, 3> get_substrate_gradient(std::size_t substrate_index) const;
	// PhysiCore position spans have mesh dimension; mesh queries need three components.
	std::array<double, 3> position_3d();
	int type_ = 0;
	bool out_of_domain_ = false;

public:
	explicit physicore_core_entity(physicore_implementation& implementation);
	~physicore_core_entity() override;
	physicore_core_entity(const physicore_core_entity&) = delete;
	physicore_core_entity& operator=(const physicore_core_entity&) = delete;	physicore_agent* get_physicore_agent() const { return agent_; }
	void release_physicore_agent() { agent_ = nullptr; }
	void cache_internalized_substrates_for_removal();

	double* position() override { return agent_->position().data(); }
	double& get_total_volume() override { return agent_->volume(); }
	void set_total_volume(double volume) override { agent_->volume() = volume; }
	void update_voxel_index() override;
	void release_internalized_substrates() override;
	void set_internal_uptake_constants(double dt) override;
	void register_microenvironment(Microenvironment_Interface* env) override;
	Microenvironment_Interface* get_microenvironment_interface() override;
	int& ID() override { return ID_; }
	int& index() override { return index_; }
	bool is_active() override { return agent_->is_active() != 0; }
	void set_is_active(bool value) override { agent_->is_active() = value ? 1 : 0; }
	double* secretion_rates() override { return agent_->secretion_rates().data(); }
	double* saturation_densities() override { return agent_->saturation_densities().data(); }
	double* uptake_rates() override { return agent_->uptake_rates().data(); }
	double* net_export_rates() override { return agent_->net_export_rates().data(); }
	double* internalized_total_substrates() override { return agent_->internalized_substrates().data(); }
	double* fraction_released_at_death() override { return agent_->fraction_released_at_death().data(); }
	double* fraction_transferred_when_ingested() override { return agent_->fraction_transferred_when_ingested().data(); }
	void simulate_secretion_and_uptake(double dt) override;
	int get_current_voxel_index() override { return cached_voxel_index_; }
	double* nearest_density_vector() override;
	std::vector<double>& nearest_gradient(int s) override;
	std::vector<std::vector<double>>& nearest_gradient_vector() override;

	int type() override { return type_; }
	void set_type(int value) override;
	double* velocity() override { return agent_->velocity().data(); }
	double& radius() override { return agent_->radius(); }
	bool is_movable() override;
	void set_is_movable(bool value) override;
	bool& is_out_of_domain() override { return out_of_domain_; }
	std::vector<PhysiCell::CoreEntityPIMPL*>& neighbors() override;
	double& cell_BM_adhesion_strength() override { return agent_->cell_BM_adhesion_strength(); }
	double& cell_BM_repulsion_strength() override { return agent_->cell_BM_repulsion_strength(); }
	bool is_motile() override;
	void set_is_motile(bool value) override;
	double& persistence_time() override { return agent_->persistence_time(); }
	double& migration_speed() override { return agent_->migration_speed(); }
	double* migration_bias_direction() override { return agent_->migration_bias_direction().data(); }
	double& migration_bias() override { return agent_->migration_bias(); }
	double* motility_vector() override { return agent_->motility_vector().data(); }
	bool restrict_to_2d() override;
	void set_restrict_to_2d(bool value) override;
	int chemotaxis_index() override;
	void set_chemotaxis_index(int value) override;
	int chemotaxis_direction() override;
	void set_chemotaxis_direction(int value) override;
	double* chemotactic_sensitivities() override { return agent_->chemotactic_sensitivities().data(); }
	double& cell_cell_adhesion_strength() override { return agent_->cell_cell_adhesion_strength(); }
	double& cell_cell_repulsion_strength() override { return agent_->cell_cell_repulsion_strength(); }
	double* cell_adhesion_affinities() override { return agent_->cell_adhesion_affinities().data(); }
	double& relative_maximum_adhesion_distance() override { return agent_->relative_maximum_adhesion_distance(); }
	int maximum_number_of_attachments() override;
	void set_maximum_number_of_attachments(int value) override;
	double& attachment_elastic_constant() override { return agent_->attachment_elastic_constant(); }
	double& attachment_rate() override { return agent_->attachment_rate(); }
	double& detachment_rate() override { return agent_->detachment_rate(); }
	double& simple_pressure() override { return agent_->simple_pressure(); }
	double* previous_velocity() override { return agent_->previous_velocity().data(); }
	std::vector<std::pair<PhysiCell::CoreEntityPIMPL*, bool>>& springs() override;
	double& relative_maximum_attachment_distance() override;
	double& relative_detachment_distance() override;
	double& maximum_attachment_rate() override;
	void update_max_cell_interaction_distance_in_voxel() override;
	void remove_self_from_all_neighbors() override;
	void remove_all_spring_attachments() override;
	void update_voxel_in_container() override;
	bool assign_position(double x, double y, double z) override;
	bool assign_position(const std::vector<double>& position) override;
};

}

#endif

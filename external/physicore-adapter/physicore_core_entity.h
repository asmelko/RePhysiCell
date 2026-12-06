#ifndef PHYSICORE_CORE_ENTITY_H
#define PHYSICORE_CORE_ENTITY_H

#include "../../core_interface/PhysiCell_core_entity_interface.h"
#include "physicore_agent.h"

namespace BioFVM {

class physicore_implementation;
class physicore_microenvironment_adapter;

class physicore_core_entity : public PhysiCell::CoreEntity
{
	// Properties not forwarded to agent_ are PhysiCell-typed copies (bool/int references or always
	// three-component vectors) of PhysiCore data (uint8_t/index_t/int8_t or mesh-dimension spans).
	// They are synchronized by sync_to_physicore() and sync_from_physicore().
	std::vector<double> position_{0.0, 0.0, 0.0};
	physicore_implementation& implementation_;
	physicore_microenvironment_adapter& microenvironment_;
	physicore_agent* agent_;
	static int ID_counter_;
	int ID_;
	int index_ = 0;
	bool active_ = true;
	int cached_voxel_index_ = -1;
	std::vector<std::vector<double>> gradient_cache_;
	void compute_gradient_at_voxel(int voxel_index, int substrate_index, std::vector<double>& gradient) const;
	int type_ = 0;
	bool movable_ = true;
	bool out_of_domain_ = false;
	bool motile_ = false;
	bool restrict_to_2d_ = false;
	int chemotaxis_index_ = 0;
	int chemotaxis_direction_ = 0;
	int maximum_attachments_ = 0;
	std::vector<double> velocity_{0.0, 0.0, 0.0};
	std::vector<double> previous_velocity_{0.0, 0.0, 0.0};
	std::vector<double> migration_bias_direction_{0.0, 0.0, 0.0};
	std::vector<double> motility_vector_{0.0, 0.0, 0.0};

public:
	explicit physicore_core_entity(physicore_implementation& implementation);
	~physicore_core_entity() override;
	physicore_core_entity(const physicore_core_entity&) = delete;
	physicore_core_entity& operator=(const physicore_core_entity&) = delete;
	void sync_diffusion_to_physicore();
	void sync_to_physicore();
	void sync_from_physicore();

	double* position() override { return position_.data(); }
	double& get_total_volume() override { return agent_->volume(); }
	void set_total_volume(double volume) override { agent_->volume() = volume; }
	void update_voxel_index() override;
	void release_internalized_substrates() override;
	void set_internal_uptake_constants(double dt) override;
	void register_microenvironment(Microenvironment_Interface* env) override;
	Microenvironment_Interface* get_microenvironment_interface() override;
	int& ID() override { return ID_; }
	int& index() override { return index_; }
	bool& is_active() override { return active_; }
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

	int& type() override { return type_; }
	double* velocity() override { return velocity_.data(); }
	double& radius() override { return agent_->radius(); }
	bool& is_movable() override { return movable_; }
	bool& is_out_of_domain() override { return out_of_domain_; }
	std::vector<PhysiCell::CoreEntityPIMPL*>& neighbors() override;
	double& cell_BM_adhesion_strength() override { return agent_->cell_BM_adhesion_strength(); }
	double& cell_BM_repulsion_strength() override { return agent_->cell_BM_repulsion_strength(); }
	bool& is_motile() override { return motile_; }
	double& persistence_time() override { return agent_->persistence_time(); }
	double& migration_speed() override { return agent_->migration_speed(); }
	double* migration_bias_direction() override { return migration_bias_direction_.data(); }
	double& migration_bias() override { return agent_->migration_bias(); }
	double* motility_vector() override { return motility_vector_.data(); }
	bool& restrict_to_2d() override { return restrict_to_2d_; }
	int& chemotaxis_index() override { return chemotaxis_index_; }
	int& chemotaxis_direction() override { return chemotaxis_direction_; }
	double* chemotactic_sensitivities() override { return agent_->chemotactic_sensitivities().data(); }
	double& cell_cell_adhesion_strength() override { return agent_->cell_cell_adhesion_strength(); }
	double& cell_cell_repulsion_strength() override { return agent_->cell_cell_repulsion_strength(); }
	double* cell_adhesion_affinities() override { return agent_->cell_adhesion_affinities().data(); }
	double& relative_maximum_adhesion_distance() override { return agent_->relative_maximum_adhesion_distance(); }
	int& maximum_number_of_attachments() override { return maximum_attachments_; }
	double& attachment_elastic_constant() override { return agent_->attachment_elastic_constant(); }
	double& attachment_rate() override { return agent_->attachment_rate(); }
	double& detachment_rate() override { return agent_->detachment_rate(); }
	double& simple_pressure() override { return agent_->simple_pressure(); }
	double* previous_velocity() override { return previous_velocity_.data(); }
	std::vector<std::pair<PhysiCell::CoreEntityPIMPL*, bool>>& springs() override;
	double& relative_maximum_attachment_distance() override;
	double& relative_detachment_distance() override;
	double& maximum_attachment_rate() override;
	int current_mechanics_voxel_index() override;
	void remove_self_from_all_neighbors() override;
	void remove_all_spring_attachments() override;
	void update_voxel_in_container() override;
	bool assign_position(double x, double y, double z) override;
	bool assign_position(const std::vector<double>& position) override;
};

}

#endif

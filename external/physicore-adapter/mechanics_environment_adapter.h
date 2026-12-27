#ifndef PHYSICORE_MECHANICS_ENVIRONMENT_ADAPTER_H
#define PHYSICORE_MECHANICS_ENVIRONMENT_ADAPTER_H

#include "../../mechanics/PhysiCell_mechanics_environment_interface.h"
#include "mesh_adapter.h"
#include <physicell/environment.h>

namespace BioFVM {

class physicore_microenvironment_adapter;
class physicore_implementation;

class physicore_mechanics_environment_adapter : public PhysiCell::Mechanics_Environment_Interface
{
	physicore_implementation& implementation_;
	physicore_microenvironment_adapter& diffusion_;
	std::unique_ptr<physicore::mechanics::physicell::environment> environment_;
	std::unique_ptr<physicore_mesh_wrapper> mesh_;
	bool neighbors_current_ = false;

	physicore::mechanics::physicell::environment& environment() const;
	physicore_mesh_wrapper& mesh() const;

public:
	physicore_mechanics_environment_adapter(
		physicore_implementation& implementation,
		physicore_microenvironment_adapter& diffusion);

	void set_agents(std::shared_ptr<physicore::mechanics::physicell::mechanical_agent_container_interface> agents,
		physicore::index_t agent_types_count);
	Cartesian_Mesh& get_mechanics_mesh() override;
	const Cartesian_Mesh& get_mechanics_mesh() const override;
	void update_max_cell_interaction_distance_in_voxel(int voxel_index, double distance) override;
	// PhysiCore stores mesh bounds and voxel sizes as integers.
	void initialize(double x_start, double x_end, double y_start, double y_end,
		double z_start, double z_end, double voxel_size) override;
	void initialize(double x_start, double x_end, double y_start, double y_end,
		double z_start, double z_end, double dx, double dy, double dz) override;

	void compute_velocities(double dt) override;
	void compute_spring_attachments(double dt) override;
	void update_positions(double dt) override;
	void update_container() override;
	void add_agent_to_voxel(PhysiCell::CoreEntityPIMPL* agent, int voxel_index) override;
	void remove_agent_from_voxel(PhysiCell::CoreEntityPIMPL* agent, int voxel_index) override;
	void add_agent_to_outer_voxel(PhysiCell::CoreEntityPIMPL* agent) override;
	void register_agent(PhysiCell::CoreEntityPIMPL* agent) override;
	void remove_agent(PhysiCell::CoreEntityPIMPL* agent) override;
	bool contain_any_cell(int voxel_index) override;
	void flag_cell_for_removal(PhysiCell::CoreEntityPIMPL* agent) override;
	std::size_t remove_flagged_cells(void (*delete_cell)(int)) override;
	void attach_cells_as_spring(PhysiCell::CoreEntityPIMPL* first,
		PhysiCell::CoreEntityPIMPL* second, bool attacking_spring = false) override;
	void detach_cells_as_spring(PhysiCell::CoreEntityPIMPL* first,
		PhysiCell::CoreEntityPIMPL* second) override;
	bool is_neighbor_voxel(PhysiCell::CoreEntityPIMPL* agent,
		std::vector<double> my_center, std::vector<double> other_center, int other_index) override;
	std::vector<PhysiCell::CoreEntityPIMPL*> agents_in_my_container(PhysiCell::CoreEntityPIMPL* agent) override;
	std::vector<PhysiCell::CoreEntityPIMPL*> nearby_agents(PhysiCell::CoreEntityPIMPL* agent) override;
	std::vector<PhysiCell::CoreEntityPIMPL*> nearby_interacting_agents(PhysiCell::CoreEntityPIMPL* agent) override;

	void standard_add_basement_membrane_interactions(PhysiCell::CoreEntityPIMPL* agent, double dt) override;
	void standard_domain_edge_avoidance_interactions(PhysiCell::CoreEntityPIMPL* agent, double dt) override;
	double distance_to_domain_edge(PhysiCell::CoreEntityPIMPL* agent) override;
	void dynamic_spring_attachments(PhysiCell::CoreEntityPIMPL* agent, double dt) override;
	void standard_elastic_contact_function(PhysiCell::CoreEntityPIMPL* first,
		PhysiCell::CoreEntityPIMPL* second, double dt) override;
	void standard_elastic_contact_function_confluent_rest_length(PhysiCell::CoreEntityPIMPL* first,
		PhysiCell::CoreEntityPIMPL* second, double dt) override;
	void chemotaxis_function(PhysiCell::CoreEntityPIMPL* agent, double dt) override;
	void advanced_chemotaxis_function_normalized(PhysiCell::CoreEntityPIMPL* agent, double dt) override;
	void advanced_chemotaxis_function(PhysiCell::CoreEntityPIMPL* agent, double dt) override;
};

}

#endif

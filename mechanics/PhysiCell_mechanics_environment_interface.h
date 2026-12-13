#ifndef __PhysiCell_mechanics_environment_interface_h__
#define __PhysiCell_mechanics_environment_interface_h__

#include <cstddef>
#include <vector>
#include "../BioFVM/BioFVM_mesh.h"
#include "PhysiCell_mechanics_agent_interface.h"
#include "PhysiCell_mechanics_standard_models_interface.h"

namespace PhysiCell {

/**
 * @brief Abstract interface for the mechanics environment.
 *
 * Analogous to BioFVM::Microenvironment_Interface for the diffusion solver,
 * Mechanics_Environment_Interface abstracts the spatial grid and all core
 * mechanical operations: neighbor creation, pairwise potentials, motility,
 * basement-membrane forces, and Adams-Bashforth position integration.
 *
 * The interface is intentionally narrow: it holds the mechanics mesh and
 * exposes the five required mechanical operations plus grid lifecycle helpers.
 * Concrete implementations (e.g., mechanics_environment) own the agent grid
 * and all associated data.
 */
class Mechanics_Environment_Interface : public Mechanics_Standard_Models_Interface
{
public:
	virtual ~Mechanics_Environment_Interface() = default;

	// ========================================================================
	// Mesh access
	// ========================================================================

	/** @brief The Cartesian mesh that defines the mechanics spatial grid. */
	virtual BioFVM::Cartesian_Mesh& get_mechanics_mesh() = 0;
	virtual const BioFVM::Cartesian_Mesh& get_mechanics_mesh() const = 0;

	/** @brief Increase the voxel's maximum interaction distance if needed.
	 * Safe to call concurrently with other updates, but not with neighbor queries.
	 */
	virtual void update_max_cell_interaction_distance_in_voxel(int voxel_index, double distance) = 0;

	// ========================================================================
	// Initialization
	// ========================================================================

	virtual void initialize(double x_start, double x_end,
	                        double y_start, double y_end,
	                        double z_start, double z_end,
	                        double voxel_size) = 0;

	virtual void initialize(double x_start, double x_end,
	                        double y_start, double y_end,
	                        double z_start, double z_end,
	                        double dx, double dy, double dz) = 0;

	// ========================================================================
	// Core mechanical operations (the five required by the interface contract)
	// ========================================================================

	/**
	 * @brief Compute repulsive and adhesive pairwise potential between agents in neighboring voxels.
	 *
	 * Internally calls agent->add_potentials(other) for each neighbor pair.
	 * Also updates simple pressure and the list of neighbors for each agent.
	 * Also computes membrane interactions and motility contributions.
	 */
	virtual void compute_velocities(double dt) = 0;

	/**
	 * @brief Compute spring attachment forces and add them to the agent velocity.
	 *
	 * Updates attachments based on the attachment rates
	 * and adds spring forces to the velocity for each attached neighbor.
	 */
	virtual void compute_spring_attachments(double dt) = 0;

	/**
	 * @brief Adams-Bashforth position update for all agents.
	 *
	 * Integrates position using current and previous velocities, resets current
	 * velocity to zero, and updates the pending mechanics voxel index.
	 */
	virtual void update_positions(double dt) = 0;

	/**
	 * @brief Update the mechanics environment after all position updates are done.
	 *
	 * Updates the voxel lists of agents based on their updated positions.
	 */
	virtual void update_container() = 0;

	// ========================================================================
	// Grid lifecycle helpers
	// ========================================================================

	virtual void add_agent_to_voxel(CoreEntityPIMPL* agent, int voxel_index) = 0;
	virtual void remove_agent_from_voxel(CoreEntityPIMPL* agent, int voxel_index) = 0;
	virtual void add_agent_to_outer_voxel(CoreEntityPIMPL* agent) = 0;

	virtual void register_agent(CoreEntityPIMPL* agent) = 0;
	virtual void remove_agent(CoreEntityPIMPL* agent) = 0;
	virtual bool contain_any_cell(int voxel_index) = 0;

	/** @brief Queue an agent for serial removal; repeated flags are ignored. */
	virtual void flag_cell_for_removal(CoreEntityPIMPL* agent) = 0;
	/** @brief Remove queued agents using their current indices and return the count.
	 * Call serially, after all concurrent flagging has finished.
	 */
	virtual std::size_t remove_flagged_cells(void (*delete_cell)(int)) = 0;

	virtual void attach_cells_as_spring( CoreEntityPIMPL* pCell_1, CoreEntityPIMPL* pCell_2, bool attacking_spring = false ) = 0;
	virtual void detach_cells_as_spring( CoreEntityPIMPL* pCell_1 , CoreEntityPIMPL* pCell_2 ) = 0;

	virtual bool is_neighbor_voxel(CoreEntityPIMPL* pCell, std::vector<double> my_voxel_center, std::vector<double> other_voxel_center, int other_voxel_index) = 0;

	virtual std::vector<CoreEntityPIMPL*> agents_in_my_container( CoreEntityPIMPL* pCell ) = 0;
	virtual std::vector<CoreEntityPIMPL*> nearby_agents( CoreEntityPIMPL* pCell ) = 0;
	virtual std::vector<CoreEntityPIMPL*> nearby_interacting_agents( CoreEntityPIMPL* pCell ) = 0;

};

/** @brief Convenience accessor for the mechanics environment. */
Mechanics_Environment_Interface* mechanics_environment_i();

} // namespace PhysiCell

#endif // __PhysiCell_mechanics_environment_interface_h__

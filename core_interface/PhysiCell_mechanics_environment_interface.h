#ifndef __PhysiCell_mechanics_environment_interface_h__
#define __PhysiCell_mechanics_environment_interface_h__

#include "../BioFVM/BioFVM_mesh.h"

namespace PhysiCell {

/**
 * @brief The mechanics solver of a simulation core.
 *
 * Mechanics is split into stages, because PhysiCell runs other cell-cell interactions between them.
 * Each stage processes all cells.
 *
 * Cells own all mechanics data: position, velocity, state (neighbors, spring attachments, simple pressure)
 * and phenotype. A stage reads its inputs from the cells and has written its results back to them when it
 * returns. An implementation is free to use its own memory layout within a stage, but it must not expect
 * cells to stay unchanged between stages: custom code can modify, create and remove them.
 *
 * Cells outside of the domain (Cell::is_out_of_domain) take no part in mechanics.
 */
class Mechanics_Environment_Interface
{
public:
	virtual ~Mechanics_Environment_Interface() = default;

	/** @brief Prepare for a domain. The mesh is the one Cell_Container uses to look up nearby cells. */
	virtual void initialize(const BioFVM::Cartesian_Mesh& mechanics_mesh) = 0;

	/**
	 * @brief Update the velocity, neighbors and simple pressure of all cells.
	 *
	 * This is what Cell_Functions::update_velocity does for one cell. An implementation can replace
	 * standard_update_cell_velocity, but it has to call any other function a cell uses. Cells with no
	 * function are left unchanged. Velocities are added to, as custom code may have contributed already.
	 */
	virtual void compute_velocities(double dt) = 0;

	/** @brief Attach and detach springs between neighbors, and add the spring forces to the velocities. */
	virtual void compute_spring_attachments(double dt) = 0;

	/** @brief Move all movable cells, reset their velocities and flag those that left the domain. */
	virtual void update_positions(double dt) = 0;

	/**
	 * @brief Bring the voxels of all cells up to date with their new positions.
	 *
	 * This covers the voxels in the Cell_Container and in the microenvironment. Cells that left the domain
	 * are isolated from the other cells. Called right after update_positions().
	 */
	virtual void update_cell_container() = 0;
};

} // namespace PhysiCell

#endif // __PhysiCell_mechanics_environment_interface_h__

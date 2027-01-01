#ifndef __PhysiCell_main_mechanics_environment_h__
#define __PhysiCell_main_mechanics_environment_h__

#include "../core_interface/PhysiCell_mechanics_environment_interface.h"
#include "PhysiCell_cell.h"
#include "PhysiCell_standard_models.h"

namespace PhysiCell {

/**
 * @brief The original (legacy) mechanics, which calls the mechanics functions of each cell.
 *
 * It works directly on the cells, so other implementations can derive from it and override only the
 * stages they replace.
 */
class MainMechanicsEnvironment : public Mechanics_Environment_Interface
{
public:
	void initialize(const BioFVM::Cartesian_Mesh&) override {}

	void compute_velocities(double dt) override
	{
		#pragma omp parallel for 
		for( int i=0; i < (*all_cells).size(); i++ )
		{
			Cell* pC = (*all_cells)[i]; 
			if( pC->functions.update_velocity && pC->is_out_of_domain == false )
			{ pC->functions.update_velocity( pC,pC->phenotype,dt ); }
		}
	}

	void compute_spring_attachments(double dt) override
	{
		#pragma omp parallel for 
		for( int i=0; i < (*all_cells).size(); i++ )
		{
			Cell* pC = (*all_cells)[i];
			if( pC->is_out_of_domain == false )
			{ dynamic_spring_attachments(pC,pC->phenotype,dt); }
		}		
		#pragma omp parallel for 
		for( int i=0; i < (*all_cells).size(); i++ )
		{
			Cell* pC = (*all_cells)[i]; 
			if( pC->is_movable )
			{
				for( int j=0; j < pC->state.spring_attachments.size(); j++ )
				{
					Cell* pC1 = pC->state.spring_attachments[j]; 
					standard_elastic_contact_function(pC,pC->phenotype,pC1,pC1->phenotype,dt);  
				}
			}
		}	
	}

	void update_positions(double dt) override
	{
		#pragma omp parallel for 
		for( int i=0; i < (*all_cells).size(); i++ )
		{
			Cell* pC = (*all_cells)[i]; 
			if( pC->is_out_of_domain == false && pC->is_movable)
			{ pC->update_position(dt); }
		}
	}

	void update_cell_container() override
	{
		for( int i=0; i < (*all_cells).size(); i++ )
		{
			Cell* pC = (*all_cells)[i];
			if( !pC->is_out_of_domain && pC->is_movable )
			{ pC->update_voxel_in_container(); }
			// update_position() flags cells that moved out of the domain; still having a
			// mechanics voxel means the cell has not been isolated yet
			else if( pC->is_out_of_domain && pC->get_current_mechanics_voxel_index() >= 0 )
			{ pC->isolate_from_domain(); }
		}
	}
};

} // namespace PhysiCell

#endif // __PhysiCell_main_mechanics_environment_h__

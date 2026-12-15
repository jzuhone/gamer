#include "GAMER.h"

#ifdef PARTICLE




//-------------------------------------------------------------------------------------------------------
// Function    :  Par_Output_TracerParticle_Mesh
// Description :  Prepare and map mesh quantities onto tracer particles at their positions
//                for storage in HDF5 snapshots
//
// Note        :  1. Invoked by Output_DumpData_Total_HDF5()
//                2. The quantities for non-tracer particles are set to __FLT_MAX__
//                3. The shock Mach number and shock dissipation rate (Par_MeshIdx_ShockMach/ShockDiss; only if the shock
//                   finder is enabled) are handled differently from the other fields
//                   --> they are computed by the shock finder in each patch group and always mapped onto the tracer
//                       particles by the nearest-grid-point (NGP) scheme, irrespective of PAR_TR_INTERP, since any
//                       other scheme would average the field across the shock front
//                   --> NGP does not need ghost zones to map the fields, but the shock finder itself needs
//                       SHOCK_GHOST_SIZE ghost zones (the buffer patches must have been refreshed accordingly,
//                       see Output_DumpData_Total_HDF5())
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Par_Output_TracerParticle_Mesh()
{

   const bool       IntPhase_No       = false;
   const bool       DE_Consistency_No = false;
   const real       MinDens_No        = -1.0;
   const real       MinPres_No        = -1.0;
   const real       MinTemp_No        = -1.0;
   const real       MinEntr_No        = -1.0;
   const bool       UseTracers_Yes    = true;
   const bool       TracerVelCorr_No  = false;
#  ifdef GRAVITY
   const OptPotBC_t BC_Pot            = OPT__BC_POT;
#  else
   const OptPotBC_t BC_Pot            = BC_POT_NONE;
#  endif
   const int        ParGhost          = amr->Par->GhostSizeTracer;
   const int        VarSize           = PS1 + 2*ParGhost;
   const real_par  *ParPos[3]         = { amr->Par->PosX, amr->Par->PosY, amr->Par->PosZ };
   const long_par  *ParType           = amr->Par->Type;
   const long       ParListSize       = amr->Par->ParListSize;
   const int        ParAttrNum        = amr->Par->Mesh_Attr_Num;
   const long      *ParAttrIdx        = amr->Par->Mesh_Attr_Idx;

   long AllVar_PreparePatch = ( _TOTAL | _DERIVED );

#  ifdef MHD
   AllVar_PreparePatch |= _MAG;
#  endif
#  ifdef GRAVITY
   AllVar_PreparePatch |= _POTE;
#  endif


// nothing to do if no fields have been specified
   if ( !ParAttrNum )   return;

// attributes computed by the shock finder
   int ShockMachAttr = -1, ShockDissAttr = -1;
   for (int v=0; v<ParAttrNum; v++)
   {
      if ( ParAttrIdx[v] == Par_MeshIdx_ShockMach )   ShockMachAttr = v;
      if ( ParAttrIdx[v] == Par_MeshIdx_ShockDiss )   ShockDissAttr = v;
   }

#  ifndef SHOCK_FINDER
   if ( ShockMachAttr >= 0  ||  ShockDissAttr >= 0 )
      Aux_Error( ERROR_INFO, "tracer-particle shock attributes require SHOCK_FINDER !!\n" );
#  endif


// allocate enough memory for Mesh_Attr
   for (int v=0; v<ParAttrNum; v++)
      amr->Par->Mesh_Attr[v] = (real_par*) realloc( amr->Par->Mesh_Attr[v], ParListSize*sizeof(real_par) );


// initialize the value to __FLT_MAX__ for all types of particles
   for (int  v=0; v<ParAttrNum;  v++)
   for (long p=0; p<ParListSize; p++)
      amr->Par->Mesh_Attr[v][p] = (real_par) __FLT_MAX__;


// OpenMP parallel region
#  pragma omp parallel
   {

   for (int lv=0; lv<NLEVEL; lv++)
   {
//    get the maximum number of particles in a single patch
//    --> must use "NPar" instead of "NParType[(int)PTYPE_TRACER]" since currently
//        both Var_Temp[] and InterpParPos[] still allocate memory for non-tracer particles
      int NParMax = 0;
      for (int PID=0; PID<amr->NPatchComma[lv][1]; PID++)   NParMax = MAX( NParMax, amr->patch[0][lv][PID]->NPar );

//    nothing to do if there is no particle
      if ( NParMax <= 0 )  continue;

      const double TimeNew = amr->FluSgTime[lv][ amr->FluSg[lv] ];
      const double dh      = amr->dh[lv];
      const double _dh     = 1.0/dh;

      bool  GotYou;
      long  ParID;

      real     *Var      = new real     [ 8*CUBE(VarSize) ];   // 8: number of patches per patch group
      real_par *Var_Temp = new real_par [NParMax];

//    buffers for the shock finder
#     ifdef SHOCK_FINDER
      real (*Shock_FluIn)[NCOMP_TOTAL][ CUBE(SHOCK_NXT)            ] = NULL;
      real (*Shock_MagFC)[NCOMP_MAG  ][ (SHOCK_NXT+1)*SQR(SHOCK_NXT) ] = NULL;
      real (*Shock_MagCC)             [ CUBE(SHOCK_NXT)            ] = NULL;
      real  *Shock_Out                                               = NULL;

      if ( ShockMachAttr >= 0  ||  ShockDissAttr >= 0 )
      {
         Shock_FluIn = new real [8][NCOMP_TOTAL][ CUBE(SHOCK_NXT) ];
         Shock_Out   = new real [3*CUBE(PS1)];   // ShockMach, ShockDiss, ShockResid
#        ifdef MHD
         Shock_MagFC = new real [8][NCOMP_MAG][ (SHOCK_NXT+1)*SQR(SHOCK_NXT) ];
         Shock_MagCC = new real [NCOMP_MAG][ CUBE(SHOCK_NXT) ];
#        endif
      }
#     endif

      real_par **InterpParPos = NULL;
      Aux_AllocateArray2D( InterpParPos, 3, NParMax );


//    loop over all **real** patch groups
#     pragma omp for schedule( PAR_OMP_SCHED, PAR_OMP_SCHED_CHUNK )
      for (int PID0=0; PID0<amr->NPatchComma[lv][1]; PID0+=8)
      {
//       1. find the patch groups with target tracer particles
//       --> use patch group as the calculation unit since Prepare_PatchData() only works with patch group
//       --> disadvantage: some patches may not have tracer particles ... (they will be skipped later)
         GotYou = false;

         for (int PID=PID0; PID<PID0+8; PID++)
         {
            if ( amr->patch[0][lv][PID]->NParType[(int)PTYPE_TRACER] > 0 )
            {
               GotYou = true;
               break;
            }
         }

//       nothing to do if there are no target tracer particles in the target patch group
         if ( !GotYou )    continue;


         for (int v=0; v<ParAttrNum; v++)
         {
            const long TVar = ParAttrIdx[v];

//          the shock attributes are handled separately below
            if ( TVar == Par_MeshIdx_ShockMach  ||  TVar == Par_MeshIdx_ShockDiss )   continue;

//          2. prepare the mesh data for the patch group with particles (need NSIDE_26 for ParGhost>0)
            if ( TVar & AllVar_PreparePatch )
               Prepare_PatchData( lv, TimeNew, Var, NULL, ParGhost, 1, &PID0, TVar, _NONE,
                                  OPT__FLU_INT_SCHEME, INT_NONE, UNIT_PATCH, NSIDE_26, IntPhase_No,
                                  OPT__BC_FLU, BC_Pot, MinDens_No, MinPres_No, MinTemp_No, MinEntr_No, DE_Consistency_No );

            else
            {
//###REVISE: support derived fields defined in Flu_DerivedField_BuiltIn() and Flu_DerivedField_User()
               Aux_Error( ERROR_INFO, "unsupported target field (%ld) !!\n", TVar );
            }


//          3. map quantities from mesh onto the tracer particles
            for (int PID=PID0, t=0; PID<PID0+8; PID++, t++)
            {
//             skip patches with no tracer particles
               if ( amr->patch[0][lv][PID]->NParType[(int)PTYPE_TRACER] == 0 )   continue;

               double EdgeL[3], EdgeR[3];

               for (int d=0; d<3; d++)
               {
                  EdgeL[d] = amr->patch[0][lv][PID]->EdgeL[d] - dh*ParGhost;
                  EdgeR[d] = amr->patch[0][lv][PID]->EdgeR[d] + dh*ParGhost;
               }

//             retrieve the particle position
               for (int p=0; p<amr->patch[0][lv][PID]->NPar; p++)
               {
                  ParID = amr->patch[0][lv][PID]->ParList[p];

                  if ( ParType[ParID] != PTYPE_TRACER )   continue;

                  for (int d=0; d<3; d++)   InterpParPos[d][p] = ParPos[d][ParID];
               }

               Par_MapMesh2Particles( EdgeL, EdgeR, _dh, VarSize, Var+t*CUBE(VarSize),
                                      amr->patch[0][lv][PID]->NPar, InterpParPos, ParType,
                                      amr->patch[0][lv][PID]->ParList, UseTracers_Yes, Var_Temp,
                                      TracerVelCorr_No );

//             4. update particles
               for (int p=0; p<amr->patch[0][lv][PID]->NPar; p++)
               {
                  ParID = amr->patch[0][lv][PID]->ParList[p];

                  if ( ParType[ParID] != PTYPE_TRACER )   continue;

                  amr->Par->Mesh_Attr[v][ParID] = Var_Temp[p];
               }
            } // for (int PID=PID0, t=0; PID<PID0+8; PID++, t++)
         } // for (int v=0; v<ParAttrNum; v++)


//       6. shock Mach number and dissipation rate (always mapped by NGP)
#        ifdef SHOCK_FINDER
         if ( ShockMachAttr >= 0  ||  ShockDissAttr >= 0 )
         {
//          prepare the input fields with SHOCK_GHOST_SIZE ghost zones
#           ifdef MHD
            const IntScheme_t IntScheme_FC_Shock = OPT__MAG_INT_SCHEME;
#           else
            const IntScheme_t IntScheme_FC_Shock = INT_NONE;
#           endif

            Prepare_PatchData( lv, TimeNew, Shock_FluIn[0][0], Shock_MagFC[0][0], SHOCK_GHOST_SIZE, 1, &PID0,
                               _TOTAL, _MAG, OPT__FLU_INT_SCHEME, IntScheme_FC_Shock, UNIT_PATCH, NSIDE_26,
                               IntPhase_No, OPT__BC_FLU, BC_Pot, MinDens_No, MinPres_No, MinTemp_No, MinEntr_No,
                               DE_Consistency_No );

            for (int PID=PID0, t=0; PID<PID0+8; PID++, t++)
            {
//             skip patches with no tracer particles
               if ( amr->patch[0][lv][PID]->NParType[(int)PTYPE_TRACER] == 0 )   continue;

//             convert B field from face-centered to cell-centered
#              ifdef MHD
               for (int k=0; k<SHOCK_NXT; k++)
               for (int j=0; j<SHOCK_NXT; j++)
               for (int i=0; i<SHOCK_NXT; i++)
               {
                  const int IdxCC = IDX321( i, j, k, SHOCK_NXT, SHOCK_NXT );
                  real B_CC[NCOMP_MAG];

                  MHD_GetCellCenteredBField( B_CC, Shock_MagFC[t][MAGX], Shock_MagFC[t][MAGY], Shock_MagFC[t][MAGZ],
                                             SHOCK_NXT, SHOCK_NXT, SHOCK_NXT, i, j, k );

                  Shock_MagCC[MAGX][IdxCC] = B_CC[MAGX];
                  Shock_MagCC[MAGY][IdxCC] = B_CC[MAGY];
                  Shock_MagCC[MAGZ][IdxCC] = B_CC[MAGZ];
               }
#              endif

//             compute the shock fields in the cells of this patch (without ghost zones)
               Flu_DerivedField_Shock( Shock_Out, Shock_FluIn[t][0], ( Shock_MagCC == NULL ) ? NULL : Shock_MagCC[0],
                                       3, SHOCK_NXT, SHOCK_NXT, SHOCK_NXT, SHOCK_GHOST_SIZE, dh );

//             map onto the tracer particles by the nearest grid point
//             --> deliberately not using the PAR_TR_INTERP scheme (see Note 3)
               for (int p=0; p<amr->patch[0][lv][PID]->NPar; p++)
               {
                  ParID = amr->patch[0][lv][PID]->ParList[p];

                  if ( ParType[ParID] != PTYPE_TRACER )   continue;

                  int idx[3];

                  for (int d=0; d<3; d++)
                  {
                     idx[d] = int( ( (double)ParPos[d][ParID] - amr->patch[0][lv][PID]->EdgeL[d] )*_dh );

//                   prevent round-off errors for particles lying on the patch boundaries
                     idx[d] = MAX( 0, MIN( PS1-1, idx[d] ) );
                  }

                  const int IdxCell = IDX321( idx[0], idx[1], idx[2], PS1, PS1 );

                  if ( ShockMachAttr >= 0 )   amr->Par->Mesh_Attr[ShockMachAttr][ParID] = (real_par)Shock_Out[ 0*CUBE(PS1) + IdxCell ];
                  if ( ShockDissAttr >= 0 )   amr->Par->Mesh_Attr[ShockDissAttr][ParID] = (real_par)Shock_Out[ 1*CUBE(PS1) + IdxCell ];
               }
            } // for (int PID=PID0, t=0; PID<PID0+8; PID++, t++)
         } // if ( ShockMachAttr >= 0  ||  ShockDissAttr >= 0 )
#        endif // #ifdef SHOCK_FINDER
      } // for (int PID0=0; PID0<amr->NPatchComma[lv][1]; PID0+=8)


//    5. free memory
      delete [] Var;
      delete [] Var_Temp;

#     ifdef SHOCK_FINDER
      delete [] Shock_FluIn;
      delete [] Shock_Out;
      delete [] Shock_MagFC;
      delete [] Shock_MagCC;
#     endif

      Aux_DeallocateArray2D( InterpParPos );
   } // for (int lv=0; lv<NLEVEL; lv++)

   } // end of OpenMP parallel region

} // FUNCTION : Par_Output_TracerParticle_Mesh



#endif // #ifdef PARTICLE

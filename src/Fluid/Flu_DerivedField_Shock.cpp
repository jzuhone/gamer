#include "GAMER.h"


#ifdef SHOCK_FINDER

// shock-finder thresholds are runtime parameters (see Input__Parameter and Init_Load_Parameter.cpp)
// --> see Ryu et al. 2003 (ApJ 593, 599) and Park & Ryu 2019 (ApJ 875, 2)
//     SHOCK_LIM_XIR   : minimum density compression ratio to flag a candidate cell        [1.03]
//     SHOCK_LIM_FS    : minimum fast/slow magnetosonic Mach number to accept a shock      [1.06]
//     SHOCK_VSL       : minimum slow magnetosonic speed (in units of the upstream sound speed) [0.3]
//     SHOCK_MAX_RESID : discard detections whose energy-flux consistency residual exceeds this value (<=0: off) [0]
//     SHOCK_MIN_NEIGH : isolated-cell filter: keep a detection only if it has more than this many
//                       shocked neighbors in the surrounding 5x5x5 cells                  [3]

static void Shock_DetectLine( const real rho[], const real dv[], const real bpar[], const real bpA[], const real bpB[],
                              const real pr[], const real pcr[], const int n, real out_xi[], real out_Mmag[], real out_Q[], real out_Res[] );




//-------------------------------------------------------------------------------------------------------
// Function    :  Flu_DerivedField_Shock
// Description :  Built-in derived fields "shock Mach number" and "shock dissipation rate"
//                (shock finder following Ryu et al. 2003 and Park & Ryu 2019)
//
// Note        :  1. Array size:
//                      Out  [] : NFieldOut*(NCellInX-2*NGhost)*(NCellInY-2*NGhost)*(NCellInZ-2*NGhost)
//                      FluIn[] : NCOMP_TOTAL*NCellInX*NCellInY*NCellInZ
//                      MagIn[] : NCOMP_MAG  *NCellInX*NCellInY*NCellInZ
//                2. NFieldOut must be 3
//                   --> Out[0] : fast (>0) / slow (<0) magnetosonic Mach number of the shock (0 = no shock)
//                                --> reduces to the usual sonic Mach number without MHD
//                       Out[1] : shock dissipation rate (code units of energy flux density, >= 0)
//                                = thermal energy flux generated at the shock (Ryu et al. 2003 eq. 3)
//                                = [ e_th,2 - e_th,1*xi^gamma ]*u_2,  e_th = P/(gamma-1)
//                                --> with cosmic rays (EOS_COSMIC_RAY), this is the total dissipation, i.e., the
//                                    sum of the gas and CR terms, each compared with its own reversible adiabatic
//                                    compression to the same xi:
//                                    [ (Pg2 - Pg1*xi^gamma_g)/(gamma_g-1) + (Pc2 - Pc1*xi^gamma_c)/(gamma_c-1) ]*u_2
//                                --> CR acceleration is not modeled separately
//                       Out[2] : energy-flux consistency residual of the shock (0 = no shock)
//                                = J*|e_2 - e_1| / Q, where e is the total energy flux per unit mass flux J
//                                (kinetic + enthalpy + Poynting) in the shock frame and Q is the dissipation rate
//                                --> The finder derives Ms from the normal-momentum jump only, so energy conservation is
//                                    an independent check of the sampled pre-/post-shock states. The residual is
//                                    the energy-flux imbalance measured in units of the dissipation, so it is
//                                    a rough estimate of the relative error of Out[1] (ShockDiss)
//                                --> It is large when the shock is still unresolved or sits next to another
//                                    discontinuity, and for weak shocks, where Q is a small difference of large terms
//                                --> Detections with a residual larger than SHOCK_MAX_RESID are discarded if SHOCK_MAX_RESID>0
//                3. Shocks are detected along each of the three axes, using the Rankine-Hugoniot jump conditions
//                   between the pre- and post-shock cells found next to a local minimum of div(v). For each cell
//                   the detection with the largest compression ratio is kept.
//                4. The detection stencil is wide (div(v), shock-centre declumping, upstream/downstream cells,
//                   isolated-cell filter), so NGhost must be at least SHOCK_GHOST_SIZE
//                   --> The whole input block is processed without periodic wrapping, and wrapped values only
//                       contaminate cells within 4 cells of the block boundary, which are never used
//                5. Supports EOS_GAMMA and EOS_COSMIC_RAY
//                   --> The upstream sound speed is computed from the measured pressure(s):
//                       c_s1^2 = gamma*P1/rho1 (EOS_GAMMA) or (gamma_g*Pg1 + gamma_c*Pc1)/rho1 (EOS_COSMIC_RAY)
//                   --> With cosmic rays, the momentum jump uses the total pressure Pg+Pc, and the effects of
//                       CR diffusion/streaming on the jump conditions are ignored
//
// Parameter   :  Out          : Output array
//                FluIn        : Input fluid array
//                MagIn        : Input magnetic field array (cell-centered)
//                NFieldOut    : Number of output fields
//                NCellInX/Y/Z : Size of FluIn[] and MagIn[] along each direction
//                               --> Including ghost zones
//                NGhost       : Number of ghost cells
//                dh           : Cell width (not used)
//
// Return      :  Out[]
//-------------------------------------------------------------------------------------------------------
void Flu_DerivedField_Shock( real Out[], const real FluIn[], const real MagIn[], const int NFieldOut,
                             const int NCellInX, const int NCellInY, const int NCellInZ,
                             const int NGhost, const double dh )
{

// determine the output array size
   const int NCellOutX = NCellInX - 2*NGhost;
   const int NCellOutY = NCellInY - 2*NGhost;
   const int NCellOutZ = NCellInZ - 2*NGhost;


// check
#  ifdef GAMER_DEBUG
   if ( Out   == NULL )             Aux_Error( ERROR_INFO, "Out == NULL !!\n" );
   if ( FluIn == NULL )             Aux_Error( ERROR_INFO, "FluIn == NULL !!\n" );
#  ifdef MHD
   if ( MagIn == NULL )             Aux_Error( ERROR_INFO, "MagIn == NULL !!\n" );
#  endif
   if ( NCellOutX <= 0 )            Aux_Error( ERROR_INFO, "NCellOutX (%d) <= 0 !!\n", NCellOutX );
   if ( NCellOutY <= 0 )            Aux_Error( ERROR_INFO, "NCellOutY (%d) <= 0 !!\n", NCellOutY );
   if ( NCellOutZ <= 0 )            Aux_Error( ERROR_INFO, "NCellOutZ (%d) <= 0 !!\n", NCellOutZ );
   if ( NFieldOut != 3 )            Aux_Error( ERROR_INFO, "NFieldOut (%d) != 3 !!\n", NFieldOut );
   if ( NGhost < SHOCK_GHOST_SIZE ) Aux_Error( ERROR_INFO, "NGhost (%d) < SHOCK_GHOST_SIZE (%d) !!\n", NGhost, SHOCK_GHOST_SIZE );
#  endif // #ifdef GAMER_DEBUG


// 1D arrays -> 3D arrays
   typedef real (*vla_in )[NCellInZ ][NCellInY ][NCellInX ];
   typedef real (*vla_out)[NCellOutZ][NCellOutY][NCellOutX];
   vla_in  FluIn3D = ( vla_in  )FluIn;
#  ifdef MHD
   vla_in  MagIn3D = ( vla_in  )MagIn;
#  endif
   vla_out Out3D   = ( vla_out )Out;

   const int  NX = NCellInX, NY = NCellInY, NZ = NCellInZ;
   const long NCell = (long)NX*NY*NZ;
#  define IDX( i, j, k )   ( (long)(i) + (long)NX*( (long)(j) + (long)NY*(k) ) )


// 1. primitive variables and div(v) over the whole block
//    --> div(v) is not divided by 2*dh (only its sign and relative value matter)
   const bool CheckMinPres_Yes = true;

   real *Rho = new real [NCell];
   real *Prs = new real [NCell];    // total pressure
   real *Pcr = new real [NCell];    // cosmic-ray pressure (zero without cosmic rays)
   real *Vx  = new real [NCell];
   real *Vy  = new real [NCell];
   real *Vz  = new real [NCell];
   real *Bx  = new real [NCell];
   real *By  = new real [NCell];
   real *Bz  = new real [NCell];
   real *DivV= new real [NCell];

   for (int k=0; k<NZ; k++)
   for (int j=0; j<NY; j++)
   for (int i=0; i<NX; i++)
   {
      const long t = IDX( i, j, k );
      real Emag;

#     ifdef MHD
      Bx[t] = MagIn3D[MAGX][k][j][i];
      By[t] = MagIn3D[MAGY][k][j][i];
      Bz[t] = MagIn3D[MAGZ][k][j][i];
      Emag  = (real)0.5*( SQR(Bx[t]) + SQR(By[t]) + SQR(Bz[t]) );
#     else
      Bx[t] = By[t] = Bz[t] = (real)0.0;
      Emag  = NULL_REAL;
#     endif

      const real _Dens = (real)1.0 / FluIn3D[DENS][k][j][i];

      Rho[t] = FluIn3D[DENS][k][j][i];
      Vx [t] = FluIn3D[MOMX][k][j][i] * _Dens;
      Vy [t] = FluIn3D[MOMY][k][j][i] * _Dens;
      Vz [t] = FluIn3D[MOMZ][k][j][i] * _Dens;
      Prs[t] = Hydro_Con2Pres( FluIn3D[DENS][k][j][i], FluIn3D[MOMX][k][j][i], FluIn3D[MOMY][k][j][i],
                               FluIn3D[MOMZ][k][j][i], FluIn3D[ENGY][k][j][i], &FluIn3D[NCOMP_FLUID][k][j][i],
                               CheckMinPres_Yes, MIN_PRES, PassiveFloorMask, Emag,
                               EoS_DensEint2Pres_CPUPtr, EoS_GuessHTilde_CPUPtr, EoS_HTilde2Temp_CPUPtr,
                               EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table, NULL );

#     ifdef COSMIC_RAY
      Pcr[t] = EoS_CREint2CRPres_CPUPtr( FluIn3D[CRAY][k][j][i], EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table );
#     else
      Pcr[t] = (real)0.0;
#     endif
   }

// the outermost layer has no neighbors --> set to zero (never used for the output cells)
   for (long t=0; t<NCell; t++)  DivV[t] = (real)0.0;

   for (int k=1; k<NZ-1; k++)
   for (int j=1; j<NY-1; j++)
   for (int i=1; i<NX-1; i++)
      DivV[ IDX(i,j,k) ] = Vx[IDX(i+1,j,k)] - Vx[IDX(i-1,j,k)]
                         + Vy[IDX(i,j+1,k)] - Vy[IDX(i,j-1,k)]
                         + Vz[IDX(i,j,k+1)] - Vz[IDX(i,j,k-1)];


// 2. sweep along the three axes and keep the detection with the largest compression ratio in each cell
   real *Xi   = new real [NCell];
   real *Mmag = new real [NCell];
   real *Qd   = new real [NCell];
   real *Rs   = new real [NCell];

   for (long t=0; t<NCell; t++)  Xi[t] = Mmag[t] = Qd[t] = Rs[t] = (real)0.0;

   const int NMax = MAX( NX, MAX( NY, NZ ) );
   real *lRho = new real [NMax],  *lDv = new real [NMax],  *lA  = new real [NMax],  *lB = new real [NMax];
   real *lC   = new real [NMax],  *lP  = new real [NMax],  *lPc = new real [NMax];
   real *oXi  = new real [NMax],  *oMm = new real [NMax],  *oQ  = new real [NMax],  *oR  = new real [NMax];
   long *Ids  = new long [NMax];

   for (int dir=0; dir<3; dir++)
   {
//    dir=0/1/2 : sweep along x/y/z with the parallel B component = Bx/By/Bz
      const int  n   = ( dir == 0 ) ? NX : ( dir == 1 ) ? NY : NZ;
      const int  nA  = ( dir == 0 ) ? NY : NX;     // the two other (looped) dimensions
      const int  nB  = ( dir == 2 ) ? NY : NZ;
      const real *Bpar = ( dir == 0 ) ? Bx : ( dir == 1 ) ? By : Bz;
      const real *BtA  = ( dir == 0 ) ? By : ( dir == 1 ) ? Bz : Bx;
      const real *BtB  = ( dir == 0 ) ? Bz : ( dir == 1 ) ? Bx : By;

      for (int b=0; b<nB; b++)
      for (int a=0; a<nA; a++)
      {
         for (int s=0; s<n; s++)
         {
            const long t = ( dir == 0 ) ? IDX( s, a, b ) :
                           ( dir == 1 ) ? IDX( a, s, b ) :
                                          IDX( a, b, s );
            Ids[s]  = t;
            lRho[s] = Rho[t];   lDv[s] = DivV[t];   lP[s] = Prs[t];   lPc[s] = Pcr[t];
            lA  [s] = Bpar[t];  lB  [s] = BtA[t];   lC[s] = BtB[t];
         }

         Shock_DetectLine( lRho, lDv, lA, lB, lC, lP, lPc, n, oXi, oMm, oQ, oR );

         for (int s=0; s<n; s++)
         {
            const long t = Ids[s];
            if ( oXi[s] > Xi[t] )   {  Xi[t] = oXi[s];  Mmag[t] = oMm[s];  Qd[t] = oQ[s];  Rs[t] = oR[s];  }
         }
      }
   }


// 3. remove isolated detections (fewer than SHOCK_MIN_NEIGH+1 shocked neighbors in 5x5x5 cells)
//    --> only needed for the output cells; the 5x5x5 box reaches 2 cells into the ghost zones
   for (int ko=0; ko<NCellOutZ; ko++)  {  const int k = ko + NGhost;
   for (int jo=0; jo<NCellOutY; jo++)  {  const int j = jo + NGhost;
   for (int io=0; io<NCellOutX; io++)  {  const int i = io + NGhost;

      Out3D[0][ko][jo][io] = (real)0.0;
      Out3D[1][ko][jo][io] = (real)0.0;
      Out3D[2][ko][jo][io] = (real)0.0;

      const long t = IDX( i, j, k );
      if ( Xi[t] <= (real)1.0 )  continue;

      int NNeigh = 0;
      for (int dk=-2; dk<=2; dk++)
      for (int dj=-2; dj<=2; dj++)
      for (int di=-2; di<=2; di++)
      {
         if ( di == 0  &&  dj == 0  &&  dk == 0 )  continue;
         if ( Xi[ IDX(i+di,j+dj,k+dk) ] > (real)1.0 )  NNeigh ++;
      }

      if ( NNeigh > SHOCK_MIN_NEIGH )
      {
         Out3D[0][ko][jo][io] = Mmag[t];
         Out3D[1][ko][jo][io] = Qd  [t];
         Out3D[2][ko][jo][io] = Rs  [t];
      }
   }}} // k,j,i

#  undef IDX

   delete [] Rho;  delete [] Prs;  delete [] Pcr;  delete [] Vx;  delete [] Vy;  delete [] Vz;
   delete [] Bx;   delete [] By;   delete [] Bz;  delete [] DivV;
   delete [] Xi;   delete [] Mmag; delete [] Qd;   delete [] Rs;
   delete [] lRho; delete [] lDv;  delete [] lA;  delete [] lB;   delete [] lC;  delete [] lP;  delete [] lPc;
   delete [] oXi;  delete [] oMm;  delete [] oQ;   delete [] oR;   delete [] Ids;

} // FUNCTION : Flu_DerivedField_Shock



//-------------------------------------------------------------------------------------------------------
// Function    :  Shock_DetectLine
// Description :  1D shock detection and classification along a single line of length n
//                --> candidate cells (converging flow + density jump) -> local minima of div(v) as shock centres
//                    -> declumping -> Rankine-Hugoniot jump analysis between the pre- and post-shock cells
//
// Note        :  1. Indices wrap periodically, but the contamination from the wrap never reaches the cells
//                   that are eventually used (see Flu_DerivedField_Shock)
//                2. Out arrays are overwritten for every cell (0 = no shock)
//
// Parameter   :  rho   : density
//                dv    : divergence of velocity
//                bpar  : B component parallel to the line (shock normal)
//                bpA/B : the two transverse B components
//                pr    : total pressure
//                pcr   : cosmic-ray pressure (zero without cosmic rays)
//                n     : line length
//                out_* : compression ratio xi=rho2/rho1, signed magnetosonic Mach number
//                        (>0 fast, <0 slow), and dissipation rate
//
// Return      :  out_xi[], out_Mmag[], out_Q[], out_Res[]
//-------------------------------------------------------------------------------------------------------
void Shock_DetectLine( const real rho[], const real dv[], const real bpar[], const real bpA[], const real bpB[],
                       const real pr[], const real pcr[], const int n, real out_xi[], real out_Mmag[], real out_Q[], real out_Res[] )
{

   const real limxir2 = (real)( SHOCK_LIM_XIR*SHOCK_LIM_XIR );
   const real rhojc   = ( limxir2 - (real)1.0 ) / ( limxir2 + (real)1.0 );
   const real vsl2    = (real)( SQR(SHOCK_VSL) );
   const real gamma   = (real)GAMMA;
#  ifdef COSMIC_RAY
   const real gamma_cr = (real)GAMMA_CR;
#  endif

   int  *ishock = new int  [n];
   real *btr    = new real [n];
   real *bar    = new real [n];

#  define WRAP( i )   (  ( (i) < 0 ) ? (i)+n : ( (i) >= n ) ? (i)-n : (i)  )

   for (int i=0; i<n; i++)
   {
      ishock  [i] = 0;
      out_xi  [i] = out_Mmag[i] = out_Q[i] = out_Res[i] = (real)0.0;
      btr     [i] = SQRT( SQR(bpA[i]) + SQR(bpB[i]) );
      bar     [i] = SQRT( SQR(bpar[i]) + SQR(btr[i]) );
   }

// candidate shocked cells: converging flow + density jump across the neighbors
   for (int i=0; i<n; i++)
   {
      const int  ip = WRAP( i+1 ), im = WRAP( i-1 );
      const real rhojmp = FABS( rho[ip] - rho[im] ) / ( rho[ip] + rho[im] );
      if ( dv[i] < (real)0.0  &&  rhojmp > rhojc )   ishock[i] = 1;
   }

// local minimum of div(v) among the candidates -> shock centre
   for (int i=0; i<n; i++)
   {
      if ( ishock[i] != 1 )   continue;
      const int ip = WRAP( i+1 ), im = WRAP( i-1 );
      if ( dv[i] <= dv[ip]  &&  dv[i] <= dv[im] )   ishock[i] = 2;
   }

// declump: drop a centre that has a stronger centre 2 cells away
   for (int i=0; i<n; i++)
   {
      if ( ishock[i] != 2 )   continue;
      const int i2m = WRAP( i-2 ), i2p = WRAP( i+2 );
      if ( ishock[i2m] == 2  &&  dv[i2m] < dv[i] )   ishock[i] = 1;
      if ( ishock[i2p] == 2  &&  dv[i2p] < dv[i] )   ishock[i] = 1;
   }

// jump-condition classification
   for (int i=0; i<n; i++)
   {
      if ( ishock[i] != 2 )   continue;

      const int ip = WRAP( i+1 ), im = WRAP( i-1 );
      const int iss1 = ( ishock[im] == 0 ) ? im : WRAP( i-2 );
      const int iss2 = ( ishock[ip] == 0 ) ? ip : WRAP( i+2 );

//    pre-shock (1, lower density) and post-shock (2) cells
      int idx1, idx2;
      if ( rho[iss1] < rho[iss2] )  {  idx1 = iss1;  idx2 = iss2;  }
      else                          {  idx1 = iss2;  idx2 = iss1;  }

      const real rho1 = rho[idx1], bpr1 = bpar[idx1], btr1 = btr[idx1], bar1 = bar[idx1];
      const real rho2 = rho[idx2],                                      bar2 = bar[idx2];
      const real p1   = pr [idx1], p2   = pr  [idx2];       // total pressure
      const real pc1  = pcr[idx1], pc2  = pcr [idx2];       // cosmic-ray pressure
      const real pg1  = p1 - pc1,  pg2  = p2  - pc2;        // gas pressure

      const real xir = rho2 / rho1;
      if ( xir < limxir2  ||  rho1 <= (real)0.0 )   continue;
      if ( p1 <= (real)0.0  ||  pg1 <= (real)0.0 )  continue;

//    upstream (effective) sound speed and Alfven speed components (normalized by the sound speed)
#     ifdef COSMIC_RAY
      const real cs2_1 = ( gamma*pg1 + gamma_cr*pc1 ) / rho1;
#     else
      const real cs2_1 = gamma*p1 / rho1;
#     endif
      const real cs1 = SQRT( cs2_1 );
      const real apr = ( bpr1/SQRT(rho1) ) / cs1;
      const real atr = ( btr1/SQRT(rho1) ) / cs1;

//    squared upstream sonic Mach number from the measured (total) pressure and field jump
//    --> rho1*cs1^2 = gamma*p1 without cosmic rays
      const real msr2 = xir*(  ( p2 - p1 ) + (real)0.5*( SQR(bar2) - SQR(bar1) )  ) / ( rho1*cs2_1*(xir-(real)1.0) );
      if ( msr2 < (real)0.0 )   continue;
      const real msr = SQRT( msr2 );

//    dissipation rate: thermal energy flux generated at the shock (Ryu et al. 2003 eq. 3)
//    --> u2 = u1/xi = Ms*cs1/xi
//    --> with cosmic rays, sum the gas and CR terms (total dissipation; CR acceleration is not modeled separately)
      const real u2 = msr*cs1/xir;
      real Q = ( pg2 - pg1*POW( xir, gamma ) ) / ( gamma - (real)1.0 );
#     ifdef COSMIC_RAY
      Q += ( pc2 - pc1*POW( xir, gamma_cr ) ) / ( gamma_cr - (real)1.0 );
#     endif
      Q *= u2;

//    energy-flux consistency check (shock frame, per unit mass flux J=rho1*u1; frame with zero upstream tangential velocity)
//    --> e = u^2/2 + ut^2/2 + enthalpy + Poynting flux/J
//        Poynting flux = u*Bt^2 - Bn*Bt*ut; the downstream tangential velocity ut2 follows from the tangential
//        momentum jump J*ut2 = Bn*(Bt2-Bt1); B is assumed coplanar (Bt1 and Bt2 of the same sign)
      const real u1 = msr*cs1;
      if ( u1 <= (real)0.0 )   continue;

      const real Jm  = rho1*u1;
      const real Bn  = FABS( bpr1 );
      const real Bt1 = btr1,  Bt2 = btr[idx2];
      const real ut2 = Bn*( Bt2 - Bt1 ) / Jm;

      real H1 = gamma/(gamma-(real)1.0)*pg1/rho1,  H2 = gamma/(gamma-(real)1.0)*pg2/rho2;   // enthalpy per unit mass
#     ifdef COSMIC_RAY
      H1 += gamma_cr/(gamma_cr-(real)1.0)*pc1/rho1;
      H2 += gamma_cr/(gamma_cr-(real)1.0)*pc2/rho2;
#     endif

      const real e1  = (real)0.5*SQR(u1) + H1 + SQR(Bt1)/rho1;
      const real e2  = (real)0.5*( SQR(u2) + SQR(ut2) ) + H2 + ( u2*SQR(Bt2) - Bn*Bt2*ut2 ) / Jm;
      const real Res = FABS( e2 - e1 )*Jm / FMAX( Q, (real)TINY_NUMBER );   // energy-flux imbalance relative to the dissipation

      if ( SHOCK_MAX_RESID > 0.0  &&  Res > (real)SHOCK_MAX_RESID )   continue;

      const real s    = (real)1.0 + SQR(apr) + SQR(atr);
      const real disc = SQR(s) - (real)4.0*SQR(apr);
      if ( disc < (real)0.0 )   continue;
      const real sq   = SQRT( disc );

      if ( bar2 >= bar1 )   // fast shock
      {
         const real cfa2 = (real)0.5*( s + sq );
         const real mfa  = msr / SQRT( cfa2 );

         if ( mfa >= (real)SHOCK_LIM_FS  &&  Q >= (real)0.0 )
         {
            out_xi  [i] = xir;
            out_Mmag[i] = mfa;
            out_Q   [i] = Q;
            out_Res [i] = Res;
         }
      }

      else if ( msr2 >= vsl2 )   // slow shock
      {
         const real csl2 = (real)0.5*( s - sq );

         if ( csl2 >= vsl2 )
         {
            const real msl = msr / SQRT( csl2 );

            if ( msl > (real)SHOCK_LIM_FS  &&  Q >= (real)0.0 )
            {
               out_xi  [i] =  xir;
               out_Mmag[i] = -msl;
               out_Q   [i] =  Q;
               out_Res [i] =  Res;
            }
         }
      }
   } // for (int i=0; i<n; i++)

#  undef WRAP

   delete [] ishock;
   delete [] btr;
   delete [] bar;

} // FUNCTION : Shock_DetectLine

#endif // #ifdef SHOCK_FINDER

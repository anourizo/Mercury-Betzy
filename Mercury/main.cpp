
	//////////////////////////
// Copyright (c) 2015-2019 Julian Adamek/ 2019 -2023 Farbod Hassani
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESSED OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
// THE SOFTWARE.
//////////////////////////

//////////////////////////
// main.cpp
//////////////////////////
//
// main control sequence of k-evolution N-body code based on gevolution.
// Author (k-evolution): Farbod Hassani (Université de Genève & Universitetet i Oslo)
// Author (gevolution): Julian Adamek  (Université de Genève & Observatoire de Paris & Queen Mary University of London)
//
// Last modified: Sept 22 2023  by Farbod Hassani
//
//////////////////////////
#include <stdlib.h>
#include <iostream>
#include <fstream>
#include <iomanip>    // For std::setw, std::left, std::right
#include <cstring>    // For snprintf
#include <filesystem>
#include <set>
#include <vector>
#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)
#include "class.h"
#undef MAX			// due to macro collision this has to be done BEFORE including LATfield2 headers!
#undef MIN
#endif
#include "LATfield2.hpp"
#include "metadata.hpp"
#ifdef HAVE_CLASS
#include "class_tools.hpp"
#endif
#ifdef HAVE_HICLASS
#define HAVE_HICLASS_BG HAVE_HICLASS
#include "hiclass_tools.hpp"
#endif
#include "tools.hpp"
#include "background.hpp"
#include "Particles_gevolution.hpp"
#include "gevolution.hpp"
#include "ic_basic.hpp"
#include "ic_read.hpp"
#ifdef ICGEN_PREVOLUTION
#include "ic_prevolution.hpp"
#endif
#ifdef ICGEN_FALCONIC
#include "fcn/togevolution.hpp"
#endif
#include "radiation.hpp"
#include "parser.hpp"
#include "output.hpp"
#include "hibernation.hpp"
#ifdef VELOCITY
#include "velocity.hpp"
#endif

using namespace std;
using namespace LATfield2;

int main(int argc, char **argv)
{
	#ifdef BENCHMARK
		//benchmarking variables
		double ref_time, ref2_time, cycle_start_time;
		double initialization_time;
		double run_time;
		double smg_update_time=0; 
		double cycle_time=0;
		double projection_time = 0;
		double snapshot_output_time = 0;
		double spectra_output_time = 0;
		double lightcone_output_time = 0;
		double gravity_solver_time = 0;
		double fft_time = 0;
		int fft_count = 0;
		double update_q_time = 0;
		int update_q_count = 0;
		double moveParts_time = 0;
		int  moveParts_count =0;
	#endif  //BENCHMARK

	int n = 0, m = 0;
	int io_size = 0;
	int io_group_size = 0;
	int i, j, cycle = 0, snapcount = 0, pkcount = 0, restartcount = 0, usedparams, numparam = 0, numsteps, numspecies, done_hij;
	int numsteps_ncdm[MAX_PCL_SPECIES-2];
	long numpts3d;
	int box[3];
	double dtau, dtau_old, dx, tau, a, fourpiG, tmp, start_time;
	double a_smg, Hc;
	double maxvel[MAX_PCL_SPECIES];
	FILE * outfile;
	FILE * check_file;
	char filename[2*PARAM_MAX_LENGTH+24];
	string h5filename;
	char * settingsfile = NULL;
	char * precisionfile = NULL;
	parameter * params = NULL;
	metadata sim;
	cosmology cosmo;
	icsettings ic;
	double T00hom;
	double T00SMGhom;
	Real phi_hom;
	#ifdef HAVE_HICLASS_BG
		gsl_interp_accel * acc = gsl_interp_accel_alloc();
		gsl_spline * H_spline = NULL;
		gsl_spline * H_prime_spline = NULL;
		gsl_spline * H_prime_prime_spline = NULL;
		gsl_spline * rho_cdm_spline = NULL;
		gsl_spline * rho_b_spline = NULL;
		gsl_spline * rho_g_spline = NULL;
		gsl_spline * rho_crit_spline = NULL;
		gsl_spline * rho_tot_spline = NULL;
		gsl_spline * rho_ur_spline = NULL;
		gsl_spline * cs2_spline = NULL;
		gsl_spline * cs2_prime_spline = NULL;
		gsl_spline * rho_smg_spline = NULL;
		gsl_spline * rho_smg_prime_spline = NULL;
		gsl_spline * p_smg_spline = NULL;
		gsl_spline * p_smg_prime_spline = NULL;
		gsl_spline * p_tot_spline = NULL;
		gsl_spline * p_tot_prime_spline = NULL;
		gsl_spline * alpha_K_spline = NULL;
		gsl_spline * alpha_K_prime_spline = NULL;
  		gsl_spline * alpha_B_spline = NULL;
  		gsl_spline * alpha_B_prime_spline = NULL;
		gsl_spline * alpha_M_spline = NULL;
		gsl_spline * alpha_T_spline = NULL;
		gsl_spline * M_star_2_smg_spline = NULL;
		gsl_spline * D_M_star_2_smg_spline = NULL;
		gsl_spline * cs2num_spline = NULL;
		gsl_spline * kin_D_spline = NULL;
		gsl_spline * lambda_2_spline = NULL;
	#endif

	#ifndef H5_DEBUG
		H5Eset_auto2 (H5E_DEFAULT, NULL, NULL);
	#endif

	for (i=1 ; i < argc ; i++ )
	{
		if ( argv[i][0] != '-' )
			continue;
		switch(argv[i][1]) 
		{
			case 's':
				settingsfile = argv[++i]; //settings file name
				break;
			case 'n':
				n = atoi(argv[++i]); //size of the dim 1 of the processor grid
				break;
			case 'm':
				m =  atoi(argv[++i]); //size of the dim 2 of the processor grid
				break;
			case 'p':
			#if !defined(HAVE_CLASS) && !defined(HAVE_HICLASS)
			cout << "HAVE_HICLASS needs to be set at compilation to use hi_class precision files" << endl;
			exit(-100);
			#endif
			precisionfile = argv[++i];
			break;
			case 'i':
			#ifndef EXTERNAL_IO
				cout << "EXTERNAL_IO needs to be set at compilation to use the I/O server"<<endl;
				exit(-1000);
			#endif
			io_size =  atoi(argv[++i]);
			break;
			case 'g':
			#ifndef EXTERNAL_IO
				cout << "EXTERNAL_IO needs to be set at compilation to use the I/O server"<<endl;
				exit(-1000);
			#endif
			io_group_size = atoi(argv[++i]);
		}
	}

	#ifndef EXTERNAL_IO
		parallel.initialize(n,m);
	#else
	if (!io_size || !io_group_size)
	{
		cout << "invalid number of I/O tasks and group sizes for I/O server (-DEXTERNAL_IO)" << endl;
		exit(-1000);
	}
		parallel.initialize(n,m,io_size,io_group_size);
		if(parallel.isIO()) ioserver.start();
		else
	{
	#endif

// Hg banner
COUT << endl;

COUT << COLORTEXT_LIGHT_BROWN << "                                       " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "        █████   █████                  " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "       ░░███   ░░███                   " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "        ░███    ░███      ███████      " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "        ░███████████     ███░░███      " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "        ░███░░░░░███    ░███ ░███      " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "        ░███    ░███    ░███ ░███      " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "        █████   █████   ░░███████      " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "       ░░░░░   ░░░░░     ░░░░░███      " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "                         ███ ░███      " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "                        ░░██████       " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "                         ░░░░░░        " << COLORTEXT_RESET << endl;
COUT << COLORTEXT_LIGHT_BROWN << "                                       " << COLORTEXT_RESET << endl;

COUT << endl;

	COUT << "running on " << n*m << " cores." << endl;

	#if GRADIENT_ORDER > 1
	COUT << " compiled with GRADIENT_ORDER=" << GRADIENT_ORDER << endl;
	#endif

	if (settingsfile == NULL)
	{
		COUT << COLORTEXT_RED << " error" << COLORTEXT_RESET << ": no settings file specified!" << endl;
		parallel.abortForce();
	}

	COUT << " initializing..." << endl;

	start_time = MPI_Wtime();

	numparam = loadParameterFile(settingsfile, params);

	usedparams = parseMetadata(params, numparam, sim, cosmo, ic);

	COUT << " parsing of settings file completed. " << numparam << " parameters found, " << usedparams << " were used." << endl;

	sprintf(filename, "%s%s_settings_used.ini", sim.output_path, sim.basename_generic);
	saveParameterFile(filename, params, numparam);
	sprintf(filename, "%s%s_background.dat", sim.output_path, sim.basename_generic);
	outfile = fopen(filename, "w");
	
	if (sim.check_bg_file == 1)
	{
	sprintf(filename, "%s%s_check_bg.dat", sim.output_path, sim.basename_generic);
	check_file = fopen(filename, "w");
	}

	free(params);

  	#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)
		background class_background;
		thermo class_thermo;
		perturbs class_perturbs;

		if (precisionfile != NULL)
		{
			numparam = loadParameterFile(precisionfile, params);
		if(parallel.isRoot())  COUT << " Precision parameters are found and being read!" <<" The number of precision parameters are:"<<numparam << endl;
		}
		else numparam = 0;
		#ifdef HAVE_HICLASS_BG
			initializeCLASSstructures(sim, ic, cosmo, class_background, class_thermo, class_perturbs, params, numparam);
			loadBGFunctions(class_background, H_spline, "H [1/Mpc]", sim.z_in);
			loadBGFunctions(class_background, H_prime_spline, "H_prime", sim.z_in);
  			loadBGFunctions(class_background, H_prime_prime_spline, "H_prime_prime", sim.z_in);
			loadBGFunctions(class_background, rho_cdm_spline, "(.)rho_cdm", sim.z_in);
			loadBGFunctions(class_background, rho_b_spline, "(.)rho_b", sim.z_in);
			loadBGFunctions(class_background, rho_g_spline, "(.)rho_g", sim.z_in);
			loadBGFunctions(class_background, rho_crit_spline, "(.)rho_crit", sim.z_in);
			loadBGFunctions(class_background, rho_tot_spline, "(.)rho_tot", sim.z_in);
			loadBGFunctions(class_background, rho_ur_spline, "(.)rho_ur", sim.z_in);
			loadBGFunctions(class_background, cs2_spline, "c_s^2", sim.z_in);
			loadBGFunctions(class_background, cs2_prime_spline, "c_s^2_prime", sim.z_in);
			loadBGFunctions(class_background, rho_smg_spline, "(.)rho_smg", sim.z_in);
			loadBGFunctions(class_background, rho_smg_prime_spline, "(.)rho_smg_prime", sim.z_in);
			loadBGFunctions(class_background, p_smg_spline, "(.)p_smg", sim.z_in);
			loadBGFunctions(class_background, p_smg_prime_spline, "(.)p_smg_prime", sim.z_in);
			loadBGFunctions(class_background, p_tot_spline, "(.)p_tot", sim.z_in);
			loadBGFunctions(class_background, p_tot_prime_spline, "(.)p_tot_prime", sim.z_in);
			loadBGFunctions(class_background, alpha_K_spline, "kineticity_smg", sim.z_in);
			loadBGFunctions(class_background, alpha_K_prime_spline, "kineticity_prime_smg", sim.z_in);
			loadBGFunctions(class_background, alpha_B_spline, "braiding_smg", sim.z_in);
			loadBGFunctions(class_background, alpha_B_prime_spline, "braiding_prime_smg", sim.z_in);
			loadBGFunctions(class_background, alpha_M_spline, "Mpl_running_smg", sim.z_in);
			loadBGFunctions(class_background, alpha_T_spline, "tensor_excess_smg", sim.z_in);
			loadBGFunctions(class_background, M_star_2_smg_spline, "M*^2_smg", sim.z_in);
			loadBGFunctions(class_background, D_M_star_2_smg_spline, "D_M*^2_smg", sim.z_in);
			loadBGFunctions(class_background, cs2num_spline, "cs2num", sim.z_in);
			loadBGFunctions(class_background, kin_D_spline, "kin (D)", sim.z_in);
			loadBGFunctions(class_background, lambda_2_spline, "lambda_2", sim.z_in);
		#endif
	#endif

	h5filename.reserve(2*PARAM_MAX_LENGTH);
	h5filename.assign(sim.output_path);

	box[0] = sim.numpts;
	box[1] = sim.numpts;
	box[2] = sim.numpts;

	Lattice lat(3,box,GRADIENT_ORDER);
	Lattice latFT;
	latFT.initializeRealFFT(lat,0);

	Particles_gevolution<part_simple,part_simple_info,part_simple_dataType> pcls_cdm;
	Particles_gevolution<part_simple,part_simple_info,part_simple_dataType> pcls_b;
	Particles_gevolution<part_simple,part_simple_info,part_simple_dataType> pcls_ncdm[MAX_PCL_SPECIES-2];
	Field<Real> * update_cdm_fields[3];
	Field<Real> * update_b_fields[3];
	Field<Real> * update_ncdm_fields[3];
	double f_params[5];
	set<long> IDbacklog[MAX_PCL_SPECIES];

	Field<Real> phi;
	Field<Cplx> scalarFT;
	phi.initialize(lat,1);
	scalarFT.initialize(latFT,1);
	PlanFFT<Cplx> plan_phi(&phi, &scalarFT);

	Field<Real> source;
	source.initialize(lat,1);
	PlanFFT<Cplx> plan_source(&source, &scalarFT);

	Field<Real> chi;
	chi.initialize(lat,1);
	PlanFFT<Cplx> plan_chi(&chi, &scalarFT);

	Field<Real> Sij;
	Field<Cplx> SijFT;
	Sij.initialize(lat,3,3,symmetric);
	SijFT.initialize(latFT,3,3,symmetric);
	PlanFFT<Cplx> plan_Sij(&Sij, &SijFT);

	Field<Real> Bi;
	Field<Cplx> BiFT;
	Bi.initialize(lat,3);
	BiFT.initialize(latFT,3);
	PlanFFT<Cplx> plan_Bi(&Bi, &BiFT);


	// SMG
	// ------------------------------------------------------------
	// Real-space history fields.
	// These are only used by derivatives_update(), so they do not
	// need Fourier buffers or FFT plans.
	// ------------------------------------------------------------
	Field<Real> phi_old;
	phi_old.initialize(lat,1);
	phi_old.alloc();


	Field<Real> chi_old;
	chi_old.initialize(lat,1);
	chi_old.alloc();

	// ------------------------------------------------------------
	// Dynamical SMG scalar fields.
	// Reuse the existing scalarFT buffer for their FFTs.
	// This is safe because pi_k and zeta_half are transformed
	// sequentially, not simultaneously.
	// ------------------------------------------------------------
	Field<Real> zeta_half;
	Field<Cplx> scalarFT_zeta_half;
	zeta_half.initialize(lat,1);
	scalarFT_zeta_half.initialize(latFT,1);
	PlanFFT<Cplx> plan_zeta_half(&zeta_half, &scalarFT_zeta_half);

	Field<Real> pi_k;
	Field<Cplx> scalarFT_pi;
	pi_k.initialize(lat,1);
	scalarFT_pi.initialize(latFT,1);
	PlanFFT<Cplx> plan_pi_k(&pi_k, &scalarFT_pi);


	// ------------------------------------------------------------
	// Real-space time derivatives.
	// phi_prime may be Fourier-transformed only for output, but it
	// can also reuse scalarFT.
	// psi_prime is never Fourier-transformed.
	// ------------------------------------------------------------
	Field<Real> phi_prime;
	phi_prime.initialize(lat,1);
	PlanFFT<Cplx> phi_prime_plan(&phi_prime, &scalarFT);

	Field<Real> psi_prime;
	psi_prime.initialize(lat,1);
	psi_prime.alloc();


	// ------------------------------------------------------------
	// SMG energy density.
	// Keep a separate T00_smgFT for now because your cross-spectrum
	// code currently expects T00_smg(k) to survive while scalarFT is
	// overwritten by matter delta/T00.
	// ------------------------------------------------------------
	Field<Real> T00_smg;
	Field<Cplx> T00_smgFT;
	T00_smg.initialize(lat,1);
	T00_smgFT.initialize(latFT,1);
	PlanFFT<Cplx> plan_T00_smg(&T00_smg, &T00_smgFT);

	// ------------------------------------------------------------
	// Output-only density contrast reconstructed from T00_smg.
	// Allocate it only if the corresponding snapshot output is requested.
	// ------------------------------------------------------------
	const bool need_delta_smg_snapshot = (sim.out_snapshot & MASK_DELTA_SMG);
	Field<Real> delta_smg;
	Field<Real> * delta_smg_ptr = NULL;
	if (need_delta_smg_snapshot)
	{
		delta_smg.initialize(lat, 1);
		delta_smg.alloc();
		delta_smg_ptr = &delta_smg;
	}

	#ifdef HAVE_HICLASS_BG
	const bool need_delta_smg_hiclass_snapshot =
		(sim.out_snapshot & MASK_DELTA_SMG_HICLASS);
	Field<Real> delta_smg_hiclass;
	Field<Real> * delta_smg_hiclass_ptr = NULL;
	PlanFFT<Cplx> * plan_delta_smg_hiclass_ptr = NULL;
	if (need_delta_smg_hiclass_snapshot)
	{
		delta_smg_hiclass.initialize(lat, 1);
		delta_smg_hiclass_ptr = &delta_smg_hiclass;

		// Reuse scalarFT instead of allocating delta_smg_hiclassFT.
		plan_delta_smg_hiclass_ptr =
			new PlanFFT<Cplx>(&delta_smg_hiclass, &scalarFT);
	}
	#endif

	// ------------------------------------------------------------
	// Stage 2 memory optimization:
	// T0i_smg and Tij_smg are no longer stored as full 3D fields.
	// projection_Tmunu_smg() computes them locally and adds them
	// directly to Bi and Sij.
	// ------------------------------------------------------------

	// ------------------------------------------------------------
	// Matter pressure perturbation / trace source.
	// Used only in real space by update_zeta_new().
	// ------------------------------------------------------------
	Field<Real> deltaPm;
	deltaPm.initialize(lat, 1);
	deltaPm.alloc();


	// Matter scalar anisotropic-stress source:
	// Sigma_m = (rho_m + P_m) * sigma_m
	//
	// This is a scalar projection of the matter-only Tij tensor.
	// It is computed before adding Tij_smg to Sij.

	// Field<Real> Sigma_m;
	// Field<Cplx> scalarFT_Sigma_m;
	// Sigma_m.initialize(lat, 1);
	// scalarFT_Sigma_m.initialize(latFT, 1);
	// PlanFFT<Cplx> plan_Sigma_m(&Sigma_m, &scalarFT_Sigma_m);
	
	#ifdef CHECK_B
		Field<Real> Bi_check;
		Field<Cplx> BiFT_check;
		Bi_check.initialize(lat,3);
		BiFT_check.initialize(latFT,3);
		PlanFFT<Cplx> plan_Bi_check(&Bi_check, &BiFT_check);
	#endif
	#ifdef VELOCITY
		Field<Real> vi;
		Field<Cplx> viFT;
		vi.initialize(lat,3);
		viFT.initialize(latFT,3);
		PlanFFT<Cplx> plan_vi(&vi, &viFT);
		double a_old;
	#endif
	#ifdef TENSOR_EVOLUTION
		Field<Real> hij;
		Field<Real> hijprime;

		Field<Cplx> hijFT;
		Field<Cplx> hijprimeFT;

		hij.initialize(lat,3,3,symmetric);
		hijprime.initialize(lat,3,3,symmetric);

		hijFT.initialize(latFT,3,3,symmetric);
		hijprimeFT.initialize(latFT,3,3,symmetric);

		PlanFFT<Cplx> plan_hij(&hij, &hijFT);
		PlanFFT<Cplx> plan_hijprime(&hijprime, &hijprimeFT);

		hijprimeFT.alloc();
	#endif
	
	update_cdm_fields[0] = &phi;
	update_cdm_fields[1] = &chi;
	update_cdm_fields[2] = &Bi;

	update_b_fields[0] = &phi;
	update_b_fields[1] = &chi;
	update_b_fields[2] = &Bi;

	update_ncdm_fields[0] = &phi;
	update_ncdm_fields[1] = &chi;
	update_ncdm_fields[2] = &Bi;

	Site x(lat);
	rKSite kFT(latFT);

	dx = 1.0 / (double) sim.numpts;
	numpts3d = (long) sim.numpts * (long) sim.numpts * (long) sim.numpts;

	for (i = 0; i < 3; i++) // particles may never move farther than to the adjacent domain
	{
		if (lat.sizeLocal(i)-1 < sim.movelimit)
			sim.movelimit = lat.sizeLocal(i)-1;
	}
	parallel.min(sim.movelimit);
	fourpiG = 1.5 * sim.boxsize * sim.boxsize / C_SPEED_OF_LIGHT / C_SPEED_OF_LIGHT; // Just a definition to make Friedmann equation simplified! and working with normal numbers
	a = 1. / (1. + sim.z_in);
  	tau = particleHorizon
	(a, fourpiG,
    #ifdef HAVE_HICLASS_BG
    gsl_spline_eval(H_spline, 1., acc), class_background
    #else
    cosmo
    #endif
  	);

  	if (sim.Cf * dx < sim.steplimit / Hconf(a, fourpiG,
    #ifdef HAVE_HICLASS_BG
      H_spline, acc
    #else
      cosmo
    #endif
  	) )
    dtau = sim.Cf * dx;
  	else
    dtau = sim.steplimit / 	Hconf(a, fourpiG,
      #ifdef HAVE_HICLASS_BG
        H_spline, acc
      #else
        cosmo
      #endif
      );

	dtau_old = 0.;

	// ------------------------------------------------------------
	// Optional final-step limiter.
	// If prevent negative redshift is enabled, this shortens dtau
	// before the final update so that the next background step lands
	// at a = 1 instead of going to a > 1.
	// ------------------------------------------------------------
	int final_timestep_to_z0 = 0;

	auto apply_prevent_negative_redshift_to_dtau = [&]()
	{
		final_timestep_to_z0 = 0;

		if (sim.prevent_negative_redshift == 0)
			return;

		const double a_stop = 1.0;

		if (!(a < a_stop))
			return;

		auto predict_a_after_dtau = [&](double dtau_try)
		{
			double a_try = a;

			rungekutta4bg(a_try, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc,
			#else
				cosmo,
			#endif
				0.5 * dtau_try);

			rungekutta4bg(a_try, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc,
			#else
				cosmo,
			#endif
				0.5 * dtau_try);

			return a_try;
		};

		const double a_next_test = predict_a_after_dtau(dtau);

		if (a_next_test <= a_stop)
			return;

		double dtau_low = 0.0;
		double dtau_high = dtau;

		for (int iter = 0; iter < 80; iter++)
		{
			const double dtau_mid = 0.5 * (dtau_low + dtau_high);
			const double a_mid = predict_a_after_dtau(dtau_mid);

			if (a_mid > a_stop)
				dtau_high = dtau_mid;
			else
				dtau_low = dtau_mid;
		}

		dtau = 0.5 * (dtau_low + dtau_high);
		final_timestep_to_z0 = 1;

		COUT << COLORTEXT_YELLOW
			<< " final timestep shortened to prevent negative redshift: "
			<< "current z = " << (1.0 / a - 1.0)
			<< ", next step targets z = 0"
			<< ", new dtau = " << dtau
			<< COLORTEXT_RESET << endl;
	};


	if (ic.generator == ICGEN_BASIC)
		generateIC_basic(sim, ic, cosmo, fourpiG, &pcls_cdm, &pcls_b, pcls_ncdm, maxvel, &phi, &pi_k, &zeta_half, &chi, &Bi, &source, &Sij, &scalarFT, &scalarFT_pi, &scalarFT_zeta_half, &BiFT, &SijFT, &plan_phi, &plan_pi_k, &plan_zeta_half, &plan_chi, &plan_Bi, &plan_source, &plan_Sij, params, numparam);
	// generates ICs on the fly
	else if (ic.generator == ICGEN_READ_FROM_DISK)
  	readIC(sim, ic, cosmo, fourpiG, a, tau, dtau, dtau_old, &pcls_cdm, &pcls_b, pcls_ncdm, maxvel, &phi, &chi, &Bi, &source, &Sij, &scalarFT, &BiFT, &SijFT, &plan_phi, &plan_chi, &plan_Bi, &plan_source, &plan_Sij, cycle, snapcount, pkcount, restartcount, IDbacklog, params, numparam);
	#ifdef ICGEN_PREVOLUTION
		else if (ic.generator == ICGEN_PREVOLUTION)
			generateIC_prevolution(sim, ic, cosmo, fourpiG, a, tau, dtau, dtau_old, &pcls_cdm, &pcls_b, pcls_ncdm, maxvel, &phi, &chi, &Bi, &source, &Sij, &scalarFT, &BiFT, &SijFT, &plan_phi, &plan_chi, &plan_Bi, &plan_source, &plan_Sij, params, numparam);
	#endif
	#ifdef ICGEN_FALCONIC
		else if (ic.generator == ICGEN_FALCONIC)
			maxvel[0] = generateIC_FalconIC(sim, ic, cosmo, fourpiG, dtau, &pcls_cdm, pcls_ncdm, maxvel+1, &phi, &source, &chi, &Bi, &source, &Sij, &scalarFT, &BiFT, &SijFT, &plan_phi, &plan_source, &plan_chi, &plan_Bi, &plan_source, &plan_Sij);
	#endif
	else
	{
		COUT << " error: IC generator not implemented!" << endl;
		parallel.abortForce();
	}

	if (sim.baryon_flag > 1)
	{
		COUT << " error: baryon_flag > 1 after IC generation, something went wrong in IC generator!" << endl;
		parallel.abortForce();
	}

	numspecies = 1 + sim.baryon_flag + cosmo.num_ncdm;
	parallel.max<double>(maxvel, numspecies);

	if (sim.gr_flag > 0)
	{
		for (i = 0; i < numspecies; i++)
			maxvel[i] /= sqrt(maxvel[i] * maxvel[i] + 1.0);
	}

	#ifdef CHECK_B
		if (sim.vector_flag == VECTOR_ELLIPTIC)
		{
			for (kFT.first(); kFT.test(); kFT.next())
			{
				BiFT_check(kFT, 0) = BiFT(kFT, 0);
				BiFT_check(kFT, 1) = BiFT(kFT, 1);
				BiFT_check(kFT, 2) = BiFT(kFT, 2);
			}
		}
	#endif
	#ifdef VELOCITY
		a_old = a;
		projection_init(&vi);
	#endif
	#ifdef TENSOR_EVOLUTION
	for (kFT.first(); kFT.test(); kFT.next())
	{
		for (int i = 0; i < hijprimeFT.components(); i++)
			hijprimeFT(kFT, i) = Cplx(0,0);
	}
	#endif

	#ifdef BENCHMARK
		initialization_time = MPI_Wtime() - start_time;
		parallel.sum(initialization_time);
		COUT << COLORTEXT_GREEN << " initialization complete." << COLORTEXT_RESET << " BENCHMARK: " << hourMinSec(initialization_time) << endl << endl;
	#else
		COUT << COLORTEXT_GREEN << " initialization complete." << COLORTEXT_RESET << endl << endl;
	#endif

	#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)

		if(sim.fluid_flag > 0 )
		{
			if(parallel.isRoot())  cout << " \033[1;31merror:\033[0m"<< " \033[1;31merror: You are using Mercuty and asking for fluid SMG treatment at the same time! Don't know what to do!  \033[0m" << endl;
			parallel.abortForce();
		}
			if (sim.radiation_flag > 0 || sim.fluid_flag > 0)
			{
#ifndef HAVE_HICLASS_BG
				// If HAVE_HICLASS_BG is active, hi_class was already initialized above
				// in order to load the background splines. Do not initialize it twice.
				initializeCLASSstructures(sim, ic, cosmo, class_background, class_thermo, class_perturbs, params, numparam);
#endif
				if (sim.gr_flag > 0 && a < 1. / (sim.z_switch_linearchi + 1.) && (ic.generator == ICGEN_BASIC || (ic.generator == ICGEN_READ_FROM_DISK && cycle == 0)))
				{
					prepareFTchiLinear(class_background, class_perturbs, scalarFT, sim, ic, cosmo, fourpiG, a);
					plan_source.execute(FFT_BACKWARD);
					for (x.first(); x.test(); x.next())
						chi(x) += source(x);
					chi.updateHalo();
				}
			}	
		if (numparam > 0) free(params);
	#endif

	double M2_star_old = 1.0;

	#ifdef HAVE_HICLASS_BG
	if (sim.smg_source_gravity == 1 && sim.lcdm_limit_smg == 0)
	{
		M2_star_old = gsl_spline_eval(M_star_2_smg_spline, a, acc);
	}
	#endif

	#ifdef HAVE_HICLASS_BG
	bool smg_leapfrog_active = (sim.smg_deferred_activation == 0);
	bool smg_need_zeta_half_initialization = true;
	#endif

	while (true)    // main loop
	{
		for (x.first(); x.test(); x.next())
			{
				phi_old(x) = phi(x);
				chi_old(x) = chi(x);
			}

			int n_smg_steps_this_cycle = 1;
			int smg_n_required = -999;

			#ifdef HAVE_HICLASS_BG

			double smg_z_current = 1.0 / a - 1.0;
			double smg_cs2_current = 0.0;

			bool smg_substeps_ok = true;
			bool smg_activation_redshift_reached = false;
			bool smg_activate_leapfrog = false;

			if (sim.lcdm_limit_smg == 0)
			{
				smg_cs2_current = gsl_spline_eval(cs2_spline, a, acc);

				smg_n_required = estimate_smg_dynamic_substeps(
					dtau,
					dx,
					smg_cs2_current,
					sim.smg_cfl_safety
				);

				if (smg_n_required > 0)
				{
					n_smg_steps_this_cycle = smg_n_required;
				}
				else
				{
					n_smg_steps_this_cycle = 0;
				}

				smg_substeps_ok =
					(smg_n_required > 0)
					&& (n_smg_steps_this_cycle <= sim.smg_max_substeps);

				smg_activation_redshift_reached =
					(smg_z_current <= sim.smg_activation_redshift);

				smg_activate_leapfrog =
					(sim.smg_deferred_activation == 1)
					&& smg_activation_redshift_reached;

				if (smg_leapfrog_active && !smg_substeps_ok)
				{
					COUT << COLORTEXT_RED
						<< " error: SMG leapfrog is active but the dynamic scalar substep estimate is not usable. "
						<< COLORTEXT_RESET
						<< "cycle = " << cycle
						<< ", z = " << smg_z_current
						<< ", c_s^2 = " << smg_cs2_current
						<< ", n_required = " << smg_n_required
						<< ", n_this_cycle = " << n_smg_steps_this_cycle
						<< ", n_max = " << sim.smg_max_substeps
						<< endl;

					parallel.abortForce();
				}
			}

			// ------------------------------------------------------------
			// Deferred SMG scalar activation.
			// Before activation, pi/zeta are refreshed from hi_class every
			// main cycle. Once z <= smg_activation_redshift, Mercury leapfrog
			// is activated.
			// ------------------------------------------------------------
			if (
				sim.lcdm_limit_smg == 0
				&& sim.smg_deferred_activation == 1
				&& !smg_leapfrog_active
			)
			{
				refreshSMGFieldsFromHiClass(
					class_background,
					class_perturbs,
					sim,
					ic,
					cosmo,
					fourpiG,
					a,
					H_spline,
					rho_smg_spline,
					p_smg_spline,
					rho_g_spline,
					rho_ur_spline,
					rho_cdm_spline,
					rho_b_spline,
					rho_crit_spline,
					acc,
					pi_k,
					zeta_half,
					scalarFT_pi,
					scalarFT_zeta_half,
					plan_pi_k,
					plan_zeta_half
				);

				if (smg_activate_leapfrog)
				{
					if (!smg_substeps_ok)
					{
						COUT << COLORTEXT_RED
							<< " error: SMG deferred activation redshift has been reached, "
							<< "but the dynamic scalar substep estimate is not usable. "
							<< COLORTEXT_RESET
							<< "cycle = " << cycle
							<< ", z = " << smg_z_current
							<< ", activation redshift = " << sim.smg_activation_redshift
							<< ", c_s^2 = " << smg_cs2_current
							<< ", n_required = " << smg_n_required
							<< ", n_this_cycle = " << n_smg_steps_this_cycle
							<< ", n_max = " << sim.smg_max_substeps
							<< endl;

						parallel.abortForce();
					}

					smg_leapfrog_active = true;
					smg_need_zeta_half_initialization = true;

					COUT << COLORTEXT_GREEN
						<< " SMG scalar activation: starting Mercury leapfrog at cycle "
						<< cycle
						<< ", z = " << smg_z_current
						<< ", activation redshift = " << sim.smg_activation_redshift
						<< ", n_smg_steps_this_cycle = " << n_smg_steps_this_cycle
						<< COLORTEXT_RESET
						<< endl;
				}
			}

			#else

			if (sim.lcdm_limit_smg == 0)
			{
				smg_n_required = estimate_smg_dynamic_substeps(
					dtau,
					dx,
					cosmo.cs2_smg,
					sim.smg_cfl_safety
				);

				if (smg_n_required > 0)
				{
					n_smg_steps_this_cycle = smg_n_required;
				}
				else
				{
					n_smg_steps_this_cycle = 0;
				}

				if (
					smg_n_required <= 0 ||
					n_smg_steps_this_cycle > sim.smg_max_substeps
				)
				{
					COUT << COLORTEXT_RED
						<< " error: dynamic SMG scalar substep estimate is not usable. "
						<< COLORTEXT_RESET
						<< "cycle = " << cycle
						<< ", z = " << (1.0 / a - 1.0)
						<< ", c_s^2 = " << cosmo.cs2_smg
						<< ", n_required = " << smg_n_required
						<< ", n_this_cycle = " << n_smg_steps_this_cycle
						<< ", n_max = " << sim.smg_max_substeps
						<< endl;

					parallel.abortForce();
				}
			}

			#endif

		#ifdef BENCHMARK
			cycle_start_time = MPI_Wtime();
		#endif
				// construct stress-energy tensor
				projection_init(&source);
		#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)
				if (sim.radiation_flag > 0 || sim.fluid_flag > 0)
					projection_T00_project(class_background, class_perturbs, source, scalarFT, &plan_source, sim, ic, cosmo, fourpiG, a);
		#endif
		if (sim.gr_flag > 0)
		{
			projection_T00_project(&pcls_cdm, &source, a, &phi);
			if (sim.baryon_flag)
				projection_T00_project(&pcls_b, &source, a, &phi);
			for (i = 0; i < cosmo.num_ncdm; i++)
			{
				if (a >= 1. / (sim.z_switch_deltancdm[i] + 1.) && sim.numpcl[1+sim.baryon_flag+i] > 0)
					projection_T00_project(pcls_ncdm+i, &source, a, &phi);
				else if (sim.radiation_flag == 0 || (a >= 1. / (sim.z_switch_deltancdm[i] + 1.) && sim.numpcl[1+sim.baryon_flag+i] == 0))
				{
					tmp = bg_ncdm(a, cosmo, i);
					for(x.first(); x.test(); x.next())
						source(x) += tmp;
				}
			}
		}
		else
		{
			scalarProjectionCIC_project(&pcls_cdm, &source);
			if (sim.baryon_flag)
				scalarProjectionCIC_project(&pcls_b, &source);
			for (i = 0; i < cosmo.num_ncdm; i++)
			{
				if (a >= 1. / (sim.z_switch_deltancdm[i] + 1.) && sim.numpcl[1+sim.baryon_flag+i] > 0)
					scalarProjectionCIC_project(pcls_ncdm+i, &source);
			}
		}
		projection_T00_comm(&source);
		#ifdef VELOCITY
			if ((sim.out_pk & MASK_VEL) || (sim.out_snapshot & MASK_VEL))
			{
				projection_init(&Bi);
				projection_Ti0_project(&pcls_cdm, &Bi, &phi, &chi);
				vertexProjectionCIC_comm(&Bi);
				compute_vi_rescaled(cosmo, &vi, &source, &Bi, a, a_old
				#ifdef HAVE_HICLASS_BG
				, H_spline, acc
				#endif
				);
				a_old = a;
			}
		#endif

		if (sim.vector_flag == VECTOR_ELLIPTIC)
		{
			projection_init(&Bi);
			projection_T0i_project(&pcls_cdm, &Bi, &phi);
			if (sim.baryon_flag)
				projection_T0i_project(&pcls_b, &Bi, &phi);
			for (i = 0; i < cosmo.num_ncdm; i++)
			{
				if (a >= 1. / (sim.z_switch_Bncdm[i] + 1.) && sim.numpcl[1+sim.baryon_flag+i] > 0)
					projection_T0i_project(pcls_ncdm+i, &Bi, &phi);
			}
			projection_T0i_comm(&Bi);
		}

		projection_init(&Sij);
		projection_Tij_project(&pcls_cdm, &Sij, a, &phi);
		if (sim.baryon_flag)
			projection_Tij_project(&pcls_b, &Sij, a, &phi);
		if (a >= 1. / (sim.z_switch_linearchi + 1.))
		{
			for (i = 0; i < cosmo.num_ncdm; i++)
			{
				if (sim.numpcl[1+sim.baryon_flag+i] > 0)
					projection_Tij_project(pcls_ncdm+i, &Sij, a, &phi);
			}
		}
		projection_Tij_comm(&Sij);

		// ------------------------------------------------------------
		// Linear chi flag.
		// If this is true, prepareFTchiLinear() will provide the full
		// hi_class metric slip chi = phi - psi.
		// Therefore the SMG traceless Tij contribution must not be added
		// again into Sij for the chi solve.
		// ------------------------------------------------------------
		bool use_full_linear_chi_from_hiclass = false;

		#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)
		use_full_linear_chi_from_hiclass =
			(sim.radiation_flag > 0 && a < 1. / (sim.z_switch_linearchi + 1.));
		#endif

		int add_smg_Tij_to_Sij = 1;

		#ifdef HAVE_HICLASS_BG
		if (sim.lcdm_limit_smg == 0 && use_full_linear_chi_from_hiclass)
		{
			add_smg_Tij_to_Sij = 0;
		}
		#endif

		

		

		// ------------------------------------------------------------
		// Matter-only scalar anisotropic-stress projection.
		// This must be done before adding Tij_smg to Sij.
		// For nonlinear formula this shoudl be used.
		// ------------------------------------------------------------
		
		// #ifdef HAVE_HICLASS_BG
		// if (sim.lcdm_limit_smg == 0)
		// {
		// 	#ifdef BENCHMARK
		// 		ref2_time = MPI_Wtime();
		// 	#endif

		// 	// Fourier transform matter-only Sij.
		// 	plan_Sij.execute(FFT_FORWARD);

		// 	#ifdef BENCHMARK
		// 		fft_time += MPI_Wtime() - ref2_time;
		// 		fft_count += 6;
		// 		ref2_time = MPI_Wtime();
		// 	#endif

		// 	// Extract scalar trace-free longitudinal part.
		// 	projectFTscalar(SijFT, scalarFT);

		// 	// Back to real space.
		// 	plan_Sigma_m.execute(FFT_BACKWARD);

		// 	#ifdef BENCHMARK
		// 		fft_time += MPI_Wtime() - ref2_time;
		// 		fft_count++;
		// 	#endif

		// 	Sigma_m.updateHalo();
		// }
		// #endif

		#ifdef BENCHMARK
			projection_time += MPI_Wtime() - cycle_start_time;
			ref_time = MPI_Wtime();
		#endif

	if (sim.smg_source_gravity == 1 && sim.lcdm_limit_smg == 0)
		{
			Hc = Hconf(a, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc
			#else
				cosmo
			#endif
			);
		// SMG projection Tmunu
		// In the projection zeta_integer comes, since synched with particles..
		#ifdef HAVE_HICLASS_BG // hiclass used to provide quantities!
			// CHECK! the coeffs and etc!
			if (sim.vector_flag == VECTOR_ELLIPTIC)
			{
				projection_Tmunu_smg(T00_smg, dx, a, fourpiG, gsl_spline_eval(H_spline, 1., acc), phi, chi, phi_prime, pi_k, zeta_half, deltaPm, source, Bi, Sij,
				Hconf(a, fourpiG, H_spline, acc), Hconf_prime(a, fourpiG, H_spline, acc), Hconf_prime_prime(a, fourpiG, H_spline, acc),
				gsl_spline_eval(rho_smg_spline, a, acc), gsl_spline_eval(p_smg_spline, a, acc), gsl_spline_eval(p_smg_prime_spline, a, acc), gsl_spline_eval(p_tot_spline, a, acc), gsl_spline_eval(p_tot_prime_spline, a, acc), gsl_spline_eval(rho_crit_spline, 1., acc), gsl_spline_eval(rho_tot_spline, a, acc), gsl_spline_eval(alpha_K_spline, a, acc), gsl_spline_eval(alpha_B_spline, a, acc), gsl_spline_eval(alpha_M_spline, a, acc), gsl_spline_eval(alpha_T_spline, a, acc), 
				gsl_spline_eval(alpha_K_prime_spline, a, acc), gsl_spline_eval(alpha_B_prime_spline, a, acc), gsl_spline_eval(M_star_2_smg_spline, a, acc), add_smg_Tij_to_Sij, 1);
			}
			else
			{
				projection_Tmunu_smg(T00_smg, dx, a, fourpiG, gsl_spline_eval(H_spline, 1., acc), phi, chi, phi_prime, pi_k, zeta_half, deltaPm, source, Bi, Sij,
				Hconf(a, fourpiG, H_spline, acc), Hconf_prime(a, fourpiG, H_spline, acc), Hconf_prime_prime(a, fourpiG, H_spline, acc),
				gsl_spline_eval(rho_smg_spline, a, acc),  gsl_spline_eval(p_smg_spline, a, acc), gsl_spline_eval(p_smg_prime_spline, a, acc), gsl_spline_eval(p_tot_spline, a, acc), gsl_spline_eval(p_tot_prime_spline, a, acc), gsl_spline_eval(rho_crit_spline, 1., acc), gsl_spline_eval(rho_tot_spline, a, acc), gsl_spline_eval(alpha_K_spline, a, acc), gsl_spline_eval(alpha_B_spline, a, acc), gsl_spline_eval(alpha_M_spline, a, acc), gsl_spline_eval(alpha_T_spline, a, acc),
				gsl_spline_eval(alpha_K_prime_spline, a, acc), gsl_spline_eval(alpha_B_prime_spline, a, acc), gsl_spline_eval(M_star_2_smg_spline, a, acc), add_smg_Tij_to_Sij,0);
			}
		#else // default Mercury or CLASS // No hiclass BG used
			if (sim.vector_flag == VECTOR_ELLIPTIC)
			{
				projection_Tmunu_smg(T00_smg, T0i_smg, Tij_smg, dx, a, phi, pi_k, zeta_half, cosmo.Omega_smg * pow(a , -3. * cosmo.w_smg) * (1. + cosmo.w_smg) / (cosmo.cs2_smg), cosmo.Omega_smg * pow(a , -3. * cosmo.w_smg) * (1. + cosmo.w_smg), cosmo.w_smg, cosmo.cs2_smg, Hc, sim.NL_smg, 1);
			}
			else
			{
				projection_Tmunu_smg(T00_smg, T0i_smg, Tij_smg, dx, a, phi, pi_k, zeta_half, cosmo.Omega_smg * pow(a , -3. * cosmo.w_smg) * (1. + cosmo.w_smg) / (cosmo.cs2_smg), cosmo.Omega_smg * pow(a , -3. * cosmo.w_smg) * (1. + cosmo.w_smg), cosmo.w_smg, cosmo.cs2_smg, Hc, sim.NL_smg, 0);
			}
		#endif

		// projection_Tmunu_smg() fills deltaPm and adds the SMG contributions
		// directly into source and Bi.
		// The SMG traceless Tij contribution is added to Sij only when the
		// full linear hi_class chi is not being used, to avoid double-counting
		// the SMG slip contribution.
		deltaPm.updateHalo();

		}

		#ifdef BENCHMARK
			smg_update_time += MPI_Wtime() - ref_time;
			ref_time = MPI_Wtime();
		#endif
		// SMG projection Tmunu end	

		// Effective Planck mass squared M_*^2 from hi_class.
		// Used consistently in the modified gravitational coupling and in the vector integrating factor.

		double M2_star = 1.0;

		#ifdef HAVE_HICLASS_BG
		if (sim.smg_source_gravity == 1 && sim.lcdm_limit_smg == 0)
		{
			M2_star = gsl_spline_eval(M_star_2_smg_spline, a, acc);
		}
		#endif

		double fourpiG_smg = fourpiG / M2_star;

		double M2_star_ratio = 1.0;

		if (dtau_old > 0.)
		{
			M2_star_ratio = M2_star_old / M2_star;
		}


		// M2_star ends

		double alphaM_tensor = 0.;
		double alphaT_tensor = 0.;

		#ifdef HAVE_HICLASS_BG
		if (sim.smg_source_gravity == 1 && sim.lcdm_limit_smg == 0)
		{
			alphaM_tensor = gsl_spline_eval(alpha_M_spline, a, acc);
			alphaT_tensor = gsl_spline_eval(alpha_T_spline, a, acc);
		}
		#endif

		if (sim.gr_flag > 0)
		{
			T00hom = 0.;
			for (x.first(); x.test(); x.next())
				T00hom += source(x);
			parallel.sum<double>(T00hom);
			T00hom /= (double) numpts3d;

			T00SMGhom= 0.;
			for (x.first(); x.test(); x.next())
				T00SMGhom+= T00_smg(x);
			parallel.sum<double>(T00SMGhom);
			T00SMGhom /= (double) numpts3d;

			if (cycle % CYCLE_INFO_INTERVAL == 0)
			{
				COUT << " cycle " << cycle << ", background information: z = " << (1./a) - 1. << ", average T00 = " << T00hom << ", background model = " << cosmo.Omega_cdm + cosmo.Omega_b + bg_ncdm(a, cosmo) << endl;
			}

			if (dtau_old > 0.)
			{
				Hc = Hconf(a, fourpiG,
				#ifdef HAVE_HICLASS_BG
				H_spline, acc
				#else
				cosmo
				#endif
				);
				prepareFTsource<Real>(phi, chi, source, cosmo.Omega_cdm + cosmo.Omega_b + bg_ncdm(a, cosmo), source, 3. * Hc * dx * dx / dtau_old, fourpiG_smg * dx * dx / a, 3. * Hc * Hc * dx * dx);  // prepare nonlinear source for phi update
				#ifdef BENCHMARK
					ref2_time= MPI_Wtime();
				#endif
					plan_source.execute(FFT_FORWARD);  // go to k-space
				#ifdef BENCHMARK
					fft_time += MPI_Wtime() - ref2_time;
					fft_count++;
				#endif

				solveModifiedPoissonFT(scalarFT, scalarFT, 1. / (dx * dx), 3. * Hc / dtau_old);  // phi update (k-space)

				#ifdef BENCHMARK
					ref2_time= MPI_Wtime();
				#endif
					plan_phi.execute(FFT_BACKWARD);	 // go back to position space
				#ifdef BENCHMARK
					fft_time += MPI_Wtime() - ref2_time;
					fft_count++;
				#endif
			}
		}
		else
		{
			#ifdef BENCHMARK
				ref2_time= MPI_Wtime();
			#endif
				plan_source.execute(FFT_FORWARD);  // Newton: directly go to k-space
			#ifdef BENCHMARK
				fft_time += MPI_Wtime() - ref2_time;
				fft_count++;
			#endif

			solveModifiedPoissonFT(scalarFT, scalarFT, fourpiG / a);  // Newton: phi update (k-space)

			#ifdef BENCHMARK
				ref2_time= MPI_Wtime();
			#endif
				plan_phi.execute(FFT_BACKWARD);	 // go back to position space
			#ifdef BENCHMARK
				fft_time += MPI_Wtime() - ref2_time;
				fft_count++;
			#endif
		}

		phi.updateHalo();  // communicate halo values

		if (kFT.setCoord(0, 0, 0))
			phi_hom = scalarFT(kFT).real();


		
		// record some background data
		if (kFT.setCoord(0, 0, 0))
		    {
        // Use snprintf for safer string formatting
        char filename[512]; // Adjust the buffer size as needed
        snprintf(filename, sizeof(filename), "%s%s_background.dat", sim.output_path, sim.basename_generic);
        FILE* outfile = fopen(filename, "a");
        
        if (outfile == NULL)
        {
            std::cerr << "Error opening file for background output!" << std::endl;
            // Handle the error appropriately (e.g., exit or clean up)
        }
        else
        {
    #ifdef HAVE_HICLASS_BG
            if (cycle == 0)
            {
                // Write multi-line header with fixed-width fields
                fprintf(outfile, "# background statistics\n");
                fprintf(outfile, "# All the values except 'a' and 'T00' are computed in the hiclass.\n");
                fprintf(outfile, "# The quantities rho_x, rho_x_prime are in unit of hiclass, T00 is in the k-evolution code's unit\n");		
				fprintf(outfile, "# Constant values at end of file:\n");
				fprintf(outfile, "# fourpiG   = %24e\n", fourpiG);
				fprintf(outfile, "# H0[1/Mpc] = %24e\n", gsl_spline_eval(H_spline, 1, acc));
                
                // Header line with fixed-width fields (25 characters each)
                fprintf(outfile, "\n# %-12s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s %-24s\n",
                    "0:cycle",
                    "1:tau/boxsize",
                    "2:a",
					"3:z",
					"4:H [1/Mpc]",
                    "5:Hconf",
                    "6:Hconf_prime",
                    "7:Hconf_prime_prime",
					"8:rho_cdm",
					"9:rho_b",
					"10:rho_g",
					"11:rho_ur",
					"12:rho_crit",
					"13:rho_tot",
					"14:rho_smg",
                    "15:rho_smg_prime",
					"16:p_smg",
                    "17:p_smg_prime",
                    "18:p_tot",
                    "19:p_tot_prime",
                    "20:alpha_K",
                    "21:alpha_B",
                    "22:alpha_K_prime",
                    "23:alpha_B_prime",
					"24:alpha_M",
					"25:alpha_T",
					"26:M*^2_smg",
					"27:D_M*^2_smg",
					"28:cs2",
					"29:cs2num",
					"30:kin (D)",
					"31:phi(k=0)",
					"32:T00_hom",
					"33:T00_SMG_hom"
                );
            }
    
            // Define a format string with fixed-width fields for alignment (25 characters each)
            // Left-align each field using the '-' flag
            const char* format = " %-15d %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e %-24e\n";
    
            // Write the data with alignment
            fprintf(outfile, format,
                    cycle,                                                // 0:cycle (int)
                    tau,                                                  // 1:tau/boxsize (double)
                    a,                                                    // 2:a (double)
					1./a-1.,                                              // 3:z
                    gsl_spline_eval(H_spline, a, acc),                    // 4:H [1/Mpc]
                    Hconf(a, fourpiG, H_spline, acc),                     // 5:Hconf
                    Hconf_prime(a, fourpiG, H_spline, acc),               // 6:Hconf_prime
					Hconf_prime_prime(a, fourpiG, H_spline, acc),         // 7:Hconf_prime_prime
                    gsl_spline_eval(rho_cdm_spline, a, acc),              // 8:rho_cdm
                    gsl_spline_eval(rho_b_spline, a, acc),                // 9:rho_b
                    gsl_spline_eval(rho_g_spline, a, acc),                // 10:rho_g
                    gsl_spline_eval(rho_ur_spline, a, acc),               // 11:rho_ur
                    gsl_spline_eval(rho_crit_spline, a, acc),             // 12:rho_crit
					gsl_spline_eval(rho_tot_spline, a, acc),              // 13:rho_tot
                    gsl_spline_eval(rho_smg_spline, a, acc),              // 14:rho_smg
					gsl_spline_eval(rho_smg_prime_spline, a, acc),        // 15:rho_smg_prime
                    gsl_spline_eval(p_smg_spline, a, acc),                // 16:p_smg
                    gsl_spline_eval(p_smg_prime_spline, a, acc),          // 17:p_smg_prime
					gsl_spline_eval(p_tot_spline, a, acc),                // 18:p_tot
					gsl_spline_eval(p_tot_prime_spline, a, acc),          // 19:p_tot_prime
                    gsl_spline_eval(alpha_K_spline, a, acc),              // 20:alpha_K
                    gsl_spline_eval(alpha_B_spline, a, acc),              // 21:alpha_B
                    gsl_spline_eval(alpha_K_prime_spline, a, acc),        // 22:alpha_K_prime
                    gsl_spline_eval(alpha_B_prime_spline, a, acc),        // 23:alpha_B_prime
					gsl_spline_eval(alpha_M_spline, a, acc),              // 24:alpha_M
					gsl_spline_eval(alpha_T_spline, a, acc),              // 25:alpha_T
					gsl_spline_eval(M_star_2_smg_spline, a, acc),         // 26:M*^2_smg
					gsl_spline_eval(D_M_star_2_smg_spline, a, acc),       // 27:D_M*^2_smg
					gsl_spline_eval(cs2_spline, a, acc),                  // 28:cs2
                    gsl_spline_eval(cs2num_spline, a, acc),               // 29:cs2num
                    gsl_spline_eval(kin_D_spline, a, acc),                // 30:kin (D)
					scalarFT(kFT).real(),                                 // 31:phi(k=0)
					T00hom,                                               // 32:T00hom
					T00SMGhom                                             // 33:T00SMGhom
				); 
				

            fclose(outfile);
    #else
            if (cycle == 0)
            {
                // Write multi-line header with fixed-width fields (25 characters each)
                fprintf(outfile, "# background statistics\n");
                fprintf(outfile, "# %-25s %-25s %-25s %-25s %-25s %-25s %-25s\n",
                    "cycle",
                    "tau/boxsize",
                    "a",
                    "conformal H/H0",
                    "Hconf'/H0^2",
                    "phi(k=0)",
                    "T00(k=0)"
                );
            }

            // Define a format string with fixed-width fields for alignment (25 characters each)
            const char* format = " %-25d %-25e %-25e %-25e %-25e %-25e %-25e\n";

            // Write the data with alignment
            fprintf(outfile, format,
                    cycle, 
                    tau, 
                    a, 
                    Hconf(a, fourpiG, cosmo) / Hconf(1.0, fourpiG, cosmo), 
                    Hconf_prime(a, fourpiG, cosmo) / (Hconf(1.0, fourpiG, cosmo) * Hconf(1.0, fourpiG, cosmo)), 
                    scalarFT(kFT).real(), 
                    T00hom);
            fclose(outfile);
    #endif
        }
			}
		// done recording background data


		prepareFTsource<Real>(phi, Sij, Sij, 2. * fourpiG_smg * dx * dx / a);  // prepare nonlinear source for additional equations

		#ifdef BENCHMARK
			ref2_time= MPI_Wtime();
		#endif
			plan_Sij.execute(FFT_FORWARD);  // go to k-space
		#ifdef BENCHMARK
			fft_time += MPI_Wtime() - ref2_time;
			fft_count += 6;
		#endif

		#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)
			if (use_full_linear_chi_from_hiclass)
			{
				prepareFTchiLinear(class_background, class_perturbs, scalarFT, sim, ic, cosmo, fourpiG, a);
				projectFTscalar(SijFT, scalarFT, 1);
			}
			else
		#endif
		projectFTscalar(SijFT, scalarFT);  // construct chi by scalar projection (k-space)

		#ifdef BENCHMARK
			ref2_time= MPI_Wtime();
		#endif
			plan_chi.execute(FFT_BACKWARD);	 // go back to position space
		#ifdef BENCHMARK
			fft_time += MPI_Wtime() - ref2_time;
			fft_count++;
		#endif
			chi.updateHalo();  // communicate halo values

		derivatives_update(dtau_old, cycle, phi, phi_old, chi, chi_old, phi_prime, psi_prime); // The derivatives of phi and psi computed at step n! At cycle 0 they are 0! We should use dtau not dtau_old to be the derivative at the requested time similar to the way we update the background a_n -> a_n+1 where we use dtau!


				if (sim.vector_flag == VECTOR_ELLIPTIC)
				{
		#ifdef BENCHMARK
					ref2_time= MPI_Wtime();
		#endif
					plan_Bi.execute(FFT_FORWARD);
		#ifdef BENCHMARK
					fft_time += MPI_Wtime() - ref2_time;
					fft_count++;
		#endif
					projectFTvector(BiFT, BiFT, fourpiG_smg * dx * dx); // solve B using elliptic constraint (k-space)
		#ifdef CHECK_B
					evolveFTvector(SijFT, BiFT_check, a * a * dtau_old, M2_star_ratio);  
		#endif
				}
				else
					evolveFTvector(SijFT, BiFT, a * a * dtau_old, M2_star_ratio);  // evolve B using vector projection (k-space)
				
				M2_star_old = M2_star;

				if (sim.gr_flag > 0)
				{
		#ifdef BENCHMARK
					ref2_time= MPI_Wtime();
		#endif
					plan_Bi.execute(FFT_BACKWARD);  // go back to position space
		#ifdef BENCHMARK
					fft_time += MPI_Wtime() - ref2_time;
					fft_count += 3;
		#endif
					Bi.updateHalo();  // communicate halo values
		#ifdef TENSOR_EVOLUTION
			if (cycle == 0)
			{
				projectFTtensor(SijFT, hijFT, alphaT_tensor);
			}
			else
			{
				evolveFTtensor(
					SijFT,
					hijFT,
					hijprimeFT,
					Hconf(a, fourpiG,
				#ifdef HAVE_HICLASS_BG
						H_spline, acc
				#else
						cosmo
				#endif
					),
					alphaM_tensor,
					alphaT_tensor,
					dtau,
					dtau_old
				);
			}
		#endif
				}

		#ifdef BENCHMARK
				gravity_solver_time += MPI_Wtime() - ref_time;
				ref_time = MPI_Wtime();
		#endif


		// lightcone output
		if (sim.num_lightcone > 0)
			writeLightcones(sim, cosmo, fourpiG, a, tau, dtau, dtau_old, maxvel[0], cycle, h5filename + sim.basename_lightcone,
			#ifdef HAVE_HICLASS_BG
			class_background, H_spline, acc, alphaT_tensor,
			#endif
		&pcls_cdm, &pcls_b, pcls_ncdm, &phi, &chi, &Bi, &Sij, &BiFT, &SijFT, &plan_Bi, &plan_Sij, done_hij, IDbacklog);
		else done_hij = 0;

		#ifdef BENCHMARK
		lightcone_output_time += MPI_Wtime() - ref_time;
		ref_time = MPI_Wtime();
		#endif

		// snapshot output
		if (
			snapcount < sim.num_snapshot
			&& (
				1. / a < sim.z_snapshot[snapcount] + 1.
				|| (
					sim.prevent_negative_redshift == 1
					&& sim.z_snapshot[snapcount] <= 0.0
					&& a >= 1.0
				)
			)
		)
		{
			COUT << COLORTEXT_CYAN << " writing snapshot" << COLORTEXT_RESET << " at z = " << ((1./a) - 1.) <<  " (cycle " << cycle << "), tau/boxsize = " << tau << endl;

			#ifdef HAVE_HICLASS_BG
			if (need_delta_smg_hiclass_snapshot)
			{
				prepareDeltaSMGHiClass(
					class_background,
					class_perturbs,
					*delta_smg_hiclass_ptr,
					scalarFT,
					*plan_delta_smg_hiclass_ptr,
					sim,
					ic,
					cosmo,
					fourpiG,
					a,
					H_spline,
					rho_smg_spline,
					p_smg_spline,
					rho_g_spline,
					rho_ur_spline,
					rho_cdm_spline,
					rho_b_spline,
					rho_crit_spline,
					acc
				);
			}
			#endif


			writeSnapshots(sim, cosmo, fourpiG, fourpiG_smg, a, dtau_old, done_hij, snapcount, h5filename + sim.basename_snapshot,
			#ifdef HAVE_HICLASS_BG
			H_spline, rho_smg_spline, rho_crit_spline, acc, alphaT_tensor, delta_smg_hiclass_ptr,
			#endif
            &pcls_cdm, &pcls_b, pcls_ncdm, &phi, &pi_k, &zeta_half, &chi, &Bi, &T00_smg, delta_smg_ptr, &source, &Sij, &scalarFT, &BiFT, &SijFT, &plan_phi, &plan_chi, &plan_Bi, &plan_source, &plan_Sij
                #ifdef CHECK_B
                        , &Bi_check, &BiFT_check, &plan_Bi_check
                #endif
                #ifdef VELOCITY
                        , &vi
                #endif
                #ifdef TENSOR_EVOLUTION
                        , &hij, &hijprime, &hijFT, &hijprimeFT, &plan_hij, &plan_hijprime
                #endif
            );

			snapcount++;
		}

		#ifdef BENCHMARK
				snapshot_output_time += MPI_Wtime() - ref_time;
				ref_time = MPI_Wtime();
		#endif

		// power spectra
		if (
			pkcount < sim.num_pk
			&& (
				1. / a < sim.z_pk[pkcount] + 1.
				|| (
					sim.prevent_negative_redshift == 1
					&& sim.z_pk[pkcount] <= 0.0
					&& a >= 1.0
				)
			)
		)
		{
			COUT << COLORTEXT_CYAN << " writing power spectra" << COLORTEXT_RESET << " at z = " << ((1./a) - 1.) <<  " (cycle " << cycle << "), tau/boxsize = " << tau << endl;
			
			writeSpectra(sim, cosmo, fourpiG, fourpiG_smg, a, pkcount,
			#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)
							class_background, class_perturbs, ic,
			#ifdef HAVE_HICLASS_BG
					H_spline, acc, gsl_spline_eval(rho_smg_spline, a, acc), gsl_spline_eval(rho_crit_spline, 1., acc), alphaT_tensor,
			#endif
			#endif
				&pcls_cdm, &pcls_b, pcls_ncdm,&phi, &pi_k, &zeta_half, &chi, &Bi,&T00_smg,
				&source, &Sij,&scalarFT, &scalarFT_pi, &scalarFT_zeta_half, &BiFT,&T00_smgFT, &SijFT,&plan_phi, &plan_pi_k, &plan_zeta_half, &plan_chi,&plan_Bi, &plan_T00_smg, &plan_source, &plan_Sij
			#ifdef CHECK_B
							, &Bi_check, &BiFT_check, &plan_Bi_check
			#endif
			#ifdef VELOCITY
							, &vi, &viFT, &plan_vi
			#endif
			#ifdef TENSOR_EVOLUTION
				, &hijFT, &hijprimeFT
			#endif
				);

			if (sim.out_pk & MASK_PHI_PRIME)
			{
				writeSpectra_phi_prime(sim, cosmo, fourpiG, a, pkcount,
					#ifdef HAVE_HICLASS_BG
					H_spline, acc,
					#endif
					&phi_prime, &scalarFT, &phi_prime_plan);

			}

			pkcount++;
		}

		#ifdef EXACT_OUTPUT_REDSHIFTS
				tmp = a;
			rungekutta4bg(tmp, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc,
			#else
				cosmo,
			#endif
			0.5 * dtau);
			rungekutta4bg(tmp, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc,
			#else
				cosmo,
			#endif
			0.5 * dtau);

			if (
				pkcount < sim.num_pk
				&& !(sim.prevent_negative_redshift == 1 && sim.z_pk[pkcount] <= 0.0)
				&& 1. / tmp < sim.z_pk[pkcount] + 1.
			)
			{
					writeSpectra(sim, cosmo, fourpiG, fourpiG_smg, a, pkcount,
		#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)
								class_background, class_perturbs, ic,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc, gsl_spline_eval(rho_smg_spline, a, acc), gsl_spline_eval(rho_crit_spline, 1., acc), alphaT_tensor,
			#endif
		#endif
				&pcls_cdm, &pcls_b, pcls_ncdm,&phi, &pi_k, &zeta_half, &chi, &Bi,&T00_smg,
				&source, &Sij,&scalarFT, &scalarFT_pi, &scalarFT_zeta_half, &BiFT,&T00_smgFT, &SijFT,&plan_phi, &plan_pi_k, &plan_zeta_half, &plan_chi,&plan_Bi, &plan_T00_smg, &plan_source, &plan_Sij
			#ifdef CHECK_B
								, &Bi_check, &BiFT_check, &plan_Bi_check
			#endif
			#ifdef VELOCITY
							, &vi, &viFT, &plan_vi
			#endif
			#ifdef TENSOR_EVOLUTION
				, &hijFT, &hijprimeFT
			#endif
					);
			
			
				if (sim.out_pk & MASK_PHI_PRIME)
				{
					writeSpectra_phi_prime(sim, cosmo, fourpiG, a, pkcount,
						#ifdef HAVE_HICLASS_BG
						H_spline, acc,
						#endif
						&phi_prime, &scalarFT, &phi_prime_plan);
	
				}		
			}

  		#endif // EXACT_OUTPUT_REDSHIFTS


		#ifdef BENCHMARK
				spectra_output_time += MPI_Wtime() - ref_time;
		#endif

		if (pkcount >= sim.num_pk && snapcount >= sim.num_snapshot)
		{
			for (i = 0; i < sim.num_lightcone; i++)
			{
				if (
					sim.lightcone[i].z + 1. < 1. / a
					|| (
						sim.prevent_negative_redshift == 1
						&& sim.lightcone[i].z <= 0.0
						&& a < 1.0
					)
				)
					i = sim.num_lightcone + 1;
			}
			if (i == sim.num_lightcone) break; // simulation complete
		}

		// compute number of step subdivisions for ncdm particle updates
		for (i = 0; i < cosmo.num_ncdm; i++)
		{
			if (dtau * maxvel[i+1+sim.baryon_flag] > dx * sim.movelimit)
				numsteps_ncdm[i] = (int) ceil(dtau * maxvel[i+1+sim.baryon_flag] / dx / sim.movelimit);
			else numsteps_ncdm[i] = 1;
		}

		if (cycle % CYCLE_INFO_INTERVAL == 0)
		{
			COUT << " cycle " << cycle << ", time integration information: max |v| = " << maxvel[0] << " (cdm Courant factor = " << maxvel[0] * dtau / dx;
			if (sim.baryon_flag)
			{
				COUT << "), baryon max |v| = " << maxvel[1] << " (Courant factor = " << maxvel[1] * dtau / dx;
			}

      COUT << "), time step / Hubble time = " << Hconf(a, fourpiG,
      #ifdef HAVE_HICLASS_BG
        H_spline, acc
      #else
        cosmo
      #endif
      ) * dtau;

			for (i = 0; i < cosmo.num_ncdm; i++)
			{
				if (i == 0)
				{
					COUT << endl << " time step subdivision for ncdm species: ";
				}
				COUT << numsteps_ncdm[i] << " (max |v| = " << maxvel[i+1+sim.baryon_flag] << ")";
				if (i < cosmo.num_ncdm-1)
				{
					COUT << ", ";
				}
			}

			COUT << endl;
		}

		// SMG loop start!
		#ifdef BENCHMARK
			ref_time = MPI_Wtime();
		#endif
		if (sim.lcdm_limit_smg == 0)
		{
		#ifdef HAVE_HICLASS_BG // If we have BG values from hiclass/CLASS!

			a_smg = a;

			if (smg_leapfrog_active)
			{
				if (smg_need_zeta_half_initialization)
				{
					update_zeta(
						-dtau / (2.0 * n_smg_steps_this_cycle),
						dx,
						a_smg,
						fourpiG,
						gsl_spline_eval(H_spline, 1., acc),
						phi,
						chi,
						phi_prime,
						pi_k,
						zeta_half,
						deltaPm,
						Hconf(a_smg, fourpiG, H_spline, acc),
						Hconf_prime(a_smg, fourpiG, H_spline, acc),
						Hconf_prime_prime(a_smg, fourpiG, H_spline, acc),
						gsl_spline_eval(rho_smg_spline, a_smg, acc),
						gsl_spline_eval(p_smg_spline, a_smg, acc),
						gsl_spline_eval(p_smg_prime_spline, a_smg, acc),
						gsl_spline_eval(p_tot_spline, a_smg, acc),
						gsl_spline_eval(p_tot_prime_spline, a_smg, acc),
						gsl_spline_eval(rho_crit_spline, 1., acc),
						gsl_spline_eval(rho_tot_spline, a_smg, acc),
						gsl_spline_eval(alpha_K_spline, a_smg, acc),
						gsl_spline_eval(alpha_B_spline, a_smg, acc),
						gsl_spline_eval(alpha_M_spline, a_smg, acc),
						gsl_spline_eval(alpha_T_spline, a_smg, acc),
						gsl_spline_eval(alpha_K_prime_spline, a_smg, acc),
						gsl_spline_eval(alpha_B_prime_spline, a_smg, acc),
						gsl_spline_eval(M_star_2_smg_spline, a_smg, acc),
						sim.NL_smg
					);

					zeta_half.updateHalo();
					smg_need_zeta_half_initialization = false;
				}

				for (i=0; i<n_smg_steps_this_cycle; i++)
				{
					update_zeta(
						dtau / n_smg_steps_this_cycle,
						dx,
						a_smg,
						fourpiG,
						gsl_spline_eval(H_spline, 1., acc),
						phi,
						chi,
						phi_prime,
						pi_k,
						zeta_half,
						deltaPm,
						Hconf(a_smg, fourpiG, H_spline, acc),
						Hconf_prime(a_smg, fourpiG, H_spline, acc),
						Hconf_prime_prime(a_smg, fourpiG, H_spline, acc),
						gsl_spline_eval(rho_smg_spline, a_smg, acc),
						gsl_spline_eval(p_smg_spline, a_smg, acc),
						gsl_spline_eval(p_smg_prime_spline, a_smg, acc),
						gsl_spline_eval(p_tot_spline, a_smg, acc),
						gsl_spline_eval(p_tot_prime_spline, a_smg, acc),
						gsl_spline_eval(rho_crit_spline, 1., acc),
						gsl_spline_eval(rho_tot_spline, a_smg, acc),
						gsl_spline_eval(alpha_K_spline, a_smg, acc),
						gsl_spline_eval(alpha_B_spline, a_smg, acc),
						gsl_spline_eval(alpha_M_spline, a_smg, acc),
						gsl_spline_eval(alpha_T_spline, a_smg, acc),
						gsl_spline_eval(alpha_K_prime_spline, a_smg, acc),
						gsl_spline_eval(alpha_B_prime_spline, a_smg, acc),
						gsl_spline_eval(M_star_2_smg_spline, a_smg, acc),
						sim.NL_smg
					);

					zeta_half.updateHalo();

					rungekutta4bg(
						a_smg,
						fourpiG,
						H_spline,
						acc,
						dtau / n_smg_steps_this_cycle / 2.0
					);

					update_pi(
						dtau / n_smg_steps_this_cycle,
						dtau,
						phi,
						chi,
						psi_prime,
						pi_k,
						zeta_half,
						Hconf(a_smg, fourpiG, H_spline, acc)
					);

					pi_k.updateHalo();

					rungekutta4bg(
						a_smg,
						fourpiG,
						H_spline,
						acc,
						dtau / n_smg_steps_this_cycle / 2.0
					);
				}
			}

		#else // If not HAVE_HICLASS_BG We use  Mercury with w, c_s^2 constants.

			a_smg = a;
			//First we update zeta_half to have it at -1/2 just in the first loop
			if(cycle==0)
			{
				update_zeta(-dtau/(2.0 * n_smg_steps_this_cycle) , dx, a_smg, phi, chi, phi_prime, pi_k, zeta_half, cosmo.cs2_smg, 0., cosmo.w_smg, Hconf(a_smg, fourpiG, cosmo), Hconf_prime(a_smg, fourpiG, cosmo), sim.NL_smg);
				zeta_half.updateHalo();
			}
			for (i=0;i<n_smg_steps_this_cycle;i++)
			{
				update_zeta(dtau/ n_smg_steps_this_cycle, dx, a_smg, phi, chi, phi_prime, pi_k, zeta_half, cosmo.cs2_smg, 0., cosmo.w_smg, Hconf(a_smg, fourpiG, cosmo), Hconf_prime(a_smg, fourpiG, cosmo), sim.NL_smg);
				zeta_half.updateHalo();
				rungekutta4bg(a_smg, fourpiG, cosmo, dtau/n_smg_steps_this_cycle/2.0);
				update_pi(dtau/ n_smg_steps_this_cycle, dtau, phi, chi, psi_prime, pi_k, zeta_half, Hconf(a_smg, fourpiG, cosmo)); 
				pi_k.updateHalo();
				rungekutta4bg(a_smg, fourpiG, cosmo, dtau/n_smg_steps_this_cycle/2.0 );
			}
		#endif // SMG - LeapFrog: End
		}
		#ifdef BENCHMARK
			smg_update_time += MPI_Wtime() - ref_time;
			ref_time = MPI_Wtime();
		#endif
		
		#ifdef BENCHMARK
				ref2_time = MPI_Wtime();
		#endif
		for (i = 0; i < cosmo.num_ncdm; i++) // non-cold DM particle update
		{
			if (sim.numpcl[1+sim.baryon_flag+i] == 0) continue;

			tmp = a;

			for (j = 0; j < numsteps_ncdm[i]; j++)
			{
				f_params[0] = tmp;
				f_params[1] = tmp * tmp * sim.numpts;
				if (sim.gr_flag > 0)
					maxvel[i+1+sim.baryon_flag] = pcls_ncdm[i].updateVel(update_q, (dtau + dtau_old) / 2. / numsteps_ncdm[i], update_ncdm_fields, (1. / a < ic.z_relax + 1. ? 3 : 2), f_params);
				else
					maxvel[i+1+sim.baryon_flag] = pcls_ncdm[i].updateVel(update_q_Newton, (dtau + dtau_old) / 2. / numsteps_ncdm[i], update_ncdm_fields, ((sim.radiation_flag + sim.fluid_flag > 0 && a < 1. / (sim.z_switch_linearchi + 1.)) ? 2 : 1), f_params);

		#ifdef BENCHMARK
			update_q_count++;
			update_q_time += MPI_Wtime() - ref2_time;
			ref2_time = MPI_Wtime();
		#endif

		rungekutta4bg(tmp, fourpiG,
        #ifdef HAVE_HICLASS_BG
          H_spline, acc,
        #else
          cosmo,
        #endif
        0.5 * dtau / numsteps_ncdm[i]);
				f_params[0] = tmp;
				f_params[1] = tmp * tmp * sim.numpts;
		if (sim.gr_flag > 0)
			pcls_ncdm[i].moveParticles(update_pos, dtau / numsteps_ncdm[i], update_ncdm_fields, (1. / a < ic.z_relax + 1. ? 3 : 2), f_params);
		else
			pcls_ncdm[i].moveParticles(update_pos_Newton, dtau / numsteps_ncdm[i], NULL, 0, f_params);
		#ifdef BENCHMARK
			moveParts_count++;
			moveParts_time += MPI_Wtime() - ref2_time;
			ref2_time = MPI_Wtime();
		#endif
				rungekutta4bg(tmp, fourpiG,
          #ifdef HAVE_HICLASS_BG
            H_spline, acc,
          #else
            cosmo,
          #endif
          0.5 * dtau / numsteps_ncdm[i]);
			}
		}

		// cdm and baryon particle update
		f_params[0] = a;
		f_params[1] = a * a * sim.numpts;
		if (sim.gr_flag > 0)
		{
			maxvel[0] = pcls_cdm.updateVel(update_q, (dtau + dtau_old) / 2., update_cdm_fields, (1. / a < ic.z_relax + 1. ? 3 : 2), f_params);
			if (sim.baryon_flag)
				maxvel[1] = pcls_b.updateVel(update_q, (dtau + dtau_old) / 2., update_b_fields, (1. / a < ic.z_relax + 1. ? 3 : 2), f_params);
		}
		else
		{
			maxvel[0] = pcls_cdm.updateVel(update_q_Newton, (dtau + dtau_old) / 2., update_cdm_fields, ((sim.radiation_flag + sim.fluid_flag > 0 && a < 1. / (sim.z_switch_linearchi + 1.)) ? 2 : 1), f_params);
			if (sim.baryon_flag)
				maxvel[1] = pcls_b.updateVel(update_q_Newton, (dtau + dtau_old) / 2., update_b_fields, ((sim.radiation_flag + sim.fluid_flag > 0 && a < 1. / (sim.z_switch_linearchi + 1.)) ? 2 : 1), f_params);
		}

		#ifdef BENCHMARK
			update_q_count++;
			update_q_time += MPI_Wtime() - ref2_time;
			ref2_time = MPI_Wtime();
		#endif

		rungekutta4bg(a, fourpiG,
		#ifdef HAVE_HICLASS_BG
			H_spline, acc,
		#else
			cosmo,
		#endif
		0.5 * dtau);  // evolve background by half a time step


		parallel.max<double>(maxvel, numspecies);

		f_params[0] = a;
		f_params[1] = a * a * sim.numpts;
		if (sim.gr_flag > 0)
		{
			pcls_cdm.moveParticles(update_pos, dtau, update_cdm_fields, (1. / a < ic.z_relax + 1. ? 3 : 0), f_params);
			if (sim.baryon_flag)
				pcls_b.moveParticles(update_pos, dtau, update_b_fields, (1. / a < ic.z_relax + 1. ? 3 : 0), f_params);
		}
		else
		{
			pcls_cdm.moveParticles(update_pos_Newton, dtau, NULL, 0, f_params);
			if (sim.baryon_flag)
				pcls_b.moveParticles(update_pos_Newton, dtau, NULL, 0, f_params);
		}

		#ifdef BENCHMARK
			moveParts_count++;
			moveParts_time += MPI_Wtime() - ref2_time;
		#endif

		rungekutta4bg(a, fourpiG,
		#ifdef HAVE_HICLASS_BG
			H_spline, acc,
		#else
			cosmo,
		#endif
		0.5 * dtau);  // evolve background by half a time step

		// If this was the deliberately shortened final step, snap to a = 1.
		// This only removes roundoff-level error after the full step has already
		// been shortened consistently.
		if (sim.prevent_negative_redshift == 1 && final_timestep_to_z0 == 1)
		{
			if (a > 1.0 + 1.0e-8)
			{
				COUT << COLORTEXT_RED << " error" << COLORTEXT_RESET
					<< ": final timestep limiter failed; a = " << a
					<< " is significantly larger than 1." << endl;
				parallel.abortForce();
			}

			a = 1.0;
		}

		parallel.max<double>(maxvel, numspecies);

		if (sim.gr_flag > 0)
		{
			for (i = 0; i < numspecies; i++)
				maxvel[i] /= sqrt(maxvel[i] * maxvel[i] + 1.0);
		}
		// done particle update

		tau += dtau;

		if (sim.wallclocklimit > 0.)   // check for wallclock time limit
		{
			tmp = MPI_Wtime() - start_time;
			parallel.max(tmp);
			if (tmp > sim.wallclocklimit)   // hibernate
			{
				COUT << COLORTEXT_YELLOW << " reaching hibernation wallclock limit, hibernating..." << COLORTEXT_RESET << endl;
				COUT << COLORTEXT_CYAN << " writing hibernation point" << COLORTEXT_RESET << " at z = " << ((1./a) - 1.) <<  " (cycle " << cycle << "), tau/boxsize = " << tau << endl;
				if (sim.vector_flag == VECTOR_PARABOLIC && sim.gr_flag == 0)
					plan_Bi.execute(FFT_BACKWARD);
		#ifdef CHECK_B
				if (sim.vector_flag == VECTOR_ELLIPTIC)
				{
					plan_Bi_check.execute(FFT_BACKWARD);
					hibernate(sim, ic, cosmo, &pcls_cdm, &pcls_b, pcls_ncdm, phi, pi_k, zeta_half, chi, Bi_check, a, tau, dtau, cycle);
				}
				else
		#endif
				hibernate(sim, ic, cosmo, &pcls_cdm, &pcls_b, pcls_ncdm, phi, pi_k, zeta_half, chi, Bi, a, tau, dtau, cycle);
				break;
			}
		}

		if (
			restartcount < sim.num_restart
			&& (
				1. / a < sim.z_restart[restartcount] + 1.
				|| (
					sim.prevent_negative_redshift == 1
					&& sim.z_restart[restartcount] <= 0.0
					&& a >= 1.0
				)
			)
		)
		{
			COUT << COLORTEXT_CYAN << " writing hibernation point" << COLORTEXT_RESET << " at z = " << ((1./a) - 1.) <<  " (cycle " << cycle << "), tau/boxsize = " << tau << endl;
			if (sim.vector_flag == VECTOR_PARABOLIC && sim.gr_flag == 0)
				plan_Bi.execute(FFT_BACKWARD);
		#ifdef CHECK_B
			if (sim.vector_flag == VECTOR_ELLIPTIC)
			{
				plan_Bi_check.execute(FFT_BACKWARD);
				hibernate(sim, ic, cosmo, &pcls_cdm, &pcls_b, pcls_ncdm, phi, pi_k, zeta_half, chi, Bi, a, tau, dtau, cycle, restartcount);
			}
			else
		#endif
			hibernate(sim, ic, cosmo, &pcls_cdm, &pcls_b, pcls_ncdm, phi, pi_k, zeta_half, chi, Bi, a, tau, dtau, cycle, restartcount);
			restartcount++;
		}

		dtau_old = dtau;

		if (sim.Cf * dx < sim.steplimit / Hconf(a, fourpiG,
		#ifdef HAVE_HICLASS_BG
		H_spline, acc
		#else
		cosmo
		#endif
		))
			dtau = sim.Cf * dx;
		else
		dtau = sim.steplimit / Hconf(a, fourpiG,
		#ifdef HAVE_HICLASS_BG
			H_spline, acc
		#else
			cosmo
		#endif
		);

		// Important: this should be done after the normal dtau calculation.
		// This means the next cycle will already use the shortened dtau,
		// including SMG subcycling and particle updates.
		apply_prevent_negative_redshift_to_dtau();

		cycle++;

	#ifdef BENCHMARK
		cycle_time += MPI_Wtime()-cycle_start_time;
	#endif
	}

		COUT << COLORTEXT_GREEN << " simulation complete." << COLORTEXT_RESET << endl;

	#ifdef BENCHMARK
		ref_time = MPI_Wtime();
	#endif

	#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)
		if (sim.radiation_flag > 0 || sim.fluid_flag > 0)
			freeCLASSstructures(class_background, class_thermo, class_perturbs);
	#endif

	#ifdef BENCHMARK
		lightcone_output_time += MPI_Wtime() - ref_time;
		run_time = MPI_Wtime() - start_time;

		parallel.sum(run_time);
		parallel.sum(cycle_time);
		parallel.sum(projection_time);
		parallel.sum(snapshot_output_time);
		parallel.sum(spectra_output_time);
		parallel.sum(lightcone_output_time);
		parallel.sum(gravity_solver_time);
		parallel.sum(smg_update_time);
		parallel.sum(fft_time);
		parallel.sum(update_q_time);
		parallel.sum(moveParts_time);

		COUT << endl << "BENCHMARK" << endl;
		COUT << "total execution time  : "<<hourMinSec(run_time) << endl;
		COUT << "total number of cycles: "<< cycle << endl;
		COUT << "time consumption breakdown:" << endl;
		COUT << "initialization   : "  << hourMinSec(initialization_time) << " ; " << 100. * initialization_time/run_time <<"%."<<endl;
		COUT << "main loop        : "  << hourMinSec(cycle_time) << " ; " << 100. * cycle_time/run_time <<"%."<<endl;

		COUT << "----------- main loop: components -----------"<<endl;

		COUT << "projections                : "<< hourMinSec(projection_time) << " ; " << 100. * projection_time/cycle_time <<"%."<<endl;
	// SMG update
	COUT << "smg_update                : "<< hourMinSec(smg_update_time) << " ; " << 100. * smg_update_time/cycle_time <<"%."<<endl;
		COUT << "snapshot outputs           : "<< hourMinSec(snapshot_output_time) << " ; " << 100. * snapshot_output_time/cycle_time <<"%."<<endl;
		COUT << "lightcone outputs          : "<< hourMinSec(lightcone_output_time) << " ; " << 100. * lightcone_output_time/cycle_time <<"%."<<endl;
		COUT << "power spectra outputs      : "<< hourMinSec(spectra_output_time) << " ; " << 100. * spectra_output_time/cycle_time <<"%."<<endl;
		COUT << "update momenta (count: "<<update_q_count <<"): "<< hourMinSec(update_q_time) << " ; " << 100. * update_q_time/cycle_time <<"%."<<endl;
		COUT << "move particles (count: "<< moveParts_count <<"): "<< hourMinSec(moveParts_time) << " ; " << 100. * moveParts_time/cycle_time <<"%."<<endl;
		COUT << "gravity solver             : "<< hourMinSec(gravity_solver_time) << " ; " << 100. * gravity_solver_time/cycle_time <<"%."<<endl;
		COUT << "-- thereof Fast Fourier Transforms (count: " << fft_count <<"): "<< hourMinSec(fft_time) << " ; " << 100. * fft_time/gravity_solver_time <<"%."<<endl;
	#endif

	#ifdef EXTERNAL_IO
		ioserver.stop();
		}
	#endif
	return 0;
}

//////////////////////////
// radiation.hpp
//////////////////////////
//
// code components related to radiation and linear relativistic species
//
// Author (k-evolution): Farbod Hassani (Université de Genève & Universitetet i Oslo)
// Author: Julian Adamek (Université de Genève & Observatoire de Paris & Queen Mary University of London)
//
// Last modified: June 2018
//
//////////////////////////

#ifndef RADIATION_HEADER
#define RADIATION_HEADER

#if defined(HAVE_CLASS) || defined(HAVE_HICLASS)

//////////////////////////
// projection_T00_project (radiation module)
//////////////////////////
// Description:
//   provides a realization of the linear density field of radiation and
//   non-cold species using linear transfer functions precomputed with CLASS;
//   the contributions for the various species are included only until some
//   individual redshift values are reached (after which no linear treatment
//   is requested)
//
// Arguments:
//   class_background  CLASS structure that contains the background
//   class_perturbs    CLASS structure that contains the perturbations
//   class_spectra     CLASS structure that contains the spectra
//   source            reference to field that will contain the realization
//   scalarFT          reference to Fourier image of that field
//   plan_source       pointer to FFT planner
//   sim               simulation metadata structure
//   ic                settings for IC generation (contains the random seed)
//   cosmo             cosmological parameter structure
//   fourpiG           4 pi G (in code units)
//   a                 scale factor
//   coeff             multiplicative coefficient (default 1)
//
// Returns:
//
//////////////////////////

void projection_T00_project(background & class_background, perturbs & class_perturbs, Field<Real> & source, Field<Cplx> & scalarFT, PlanFFT<Cplx> * plan_source, metadata & sim, icsettings & ic, cosmology & cosmo, const double fourpiG, double a, double coeff = 1.)
{
	gsl_spline * tk1 = NULL;
	gsl_spline * tk2 = NULL;
	double * delta = NULL;
	double * k = NULL;
	char ncdm_name[8];
	int i, p, n = 0;
	double rescale, Omega_ncdm = 0., Omega_radi = 0., Omega_fld = 0.;
	Site x(source.lattice());
	rKSite kFT(scalarFT.lattice());

  #ifdef HAVE_HICLASS_BG
  gsl_interp_accel * acc = gsl_interp_accel_alloc();
  //Background variables EFTevolution : add as many as necessary
  gsl_spline * H_spline = NULL;
  gsl_spline * rho_smg_spline = NULL;
  gsl_spline * p_smg_spline = NULL;
  gsl_spline * rho_rad_spline = NULL;
  gsl_spline * rho_cdm_spline = NULL;
  gsl_spline * rho_b_spline = NULL;
  gsl_spline * rho_crit_spline = NULL;


  // add BG functions here
  loadBGFunctions(class_background, H_spline, "H [1/Mpc]", sim.z_in);
  loadBGFunctions(class_background, rho_smg_spline, "(.)rho_smg", sim.z_in);
  loadBGFunctions(class_background, p_smg_spline, "(.)p_smg", sim.z_in);
  loadBGFunctions(class_background, rho_rad_spline, "(.)rho_g", sim.z_in);
  loadBGFunctions(class_background, rho_cdm_spline, "(.)rho_cdm", sim.z_in);
  loadBGFunctions(class_background, rho_b_spline, "(.)rho_b", sim.z_in);
  loadBGFunctions(class_background, rho_crit_spline, "(.)rho_crit", sim.z_in);

  double Omega_smg_spl = gsl_spline_eval(rho_smg_spline, a, acc)/gsl_spline_eval(rho_crit_spline, a, acc);
  double Omega_rad_spl = gsl_spline_eval(rho_rad_spline, a, acc)/gsl_spline_eval(rho_crit_spline, a, acc);
  double Omega_m_spl = (gsl_spline_eval(rho_cdm_spline, a, acc)+gsl_spline_eval(rho_b_spline, a, acc))/gsl_spline_eval(rho_crit_spline, a, acc);
  double w_smg_spl = gsl_spline_eval(p_smg_spline, a, acc)/gsl_spline_eval(rho_smg_spline, a, acc);
  double HconfClass = gsl_spline_eval(H_spline, a, acc) * a; // H_hiclass * a (in hiclass unit)
  #else
  double HconfClass = Hconf_class( a, cosmo);
  #endif

double Hc = Hconf(a, fourpiG,
	#ifdef HAVE_HICLASS_BG
		H_spline, acc
	#else
		cosmo
	#endif
	);

	if (a < 1. / (sim.z_switch_deltarad + 1.) && cosmo.Omega_g > 0 && sim.radiation_flag == 1)
	{
    loadTransferFunctions(class_background, class_perturbs, tk1, tk2, "g", sim.boxsize, (1. / a) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );
		Omega_radi += cosmo.Omega_g;

		n = tk1->size;
		delta = (double *) malloc(n * sizeof(double));
		k = (double *) malloc(n * sizeof(double));

		for (i = 0; i < n; i++)
		{
			// Here the delta is multiplied to cosmo.Omega_g since it is \delta \rho or T_0^0.
			delta[i] = -tk1->y[i] * coeff * cosmo.Omega_g * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i] / a;
			k[i] = tk1->x[i];
		}

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);
	}

	if (a < 1. / (sim.z_switch_deltarad + 1.) && cosmo.Omega_ur > 0 && sim.radiation_flag == 1)
	{
		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, "ur", sim.boxsize, (1. / a) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );
		Omega_radi += cosmo.Omega_ur;

		if (delta == NULL)
		{
			n = tk1->size;
			delta = (double *) malloc(n * sizeof(double));
			k = (double *) malloc(n * sizeof(double));

			for (i = 0; i < n; i++)
			{
				delta[i] = -tk1->y[i] * coeff * cosmo.Omega_ur * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i] / a;
				k[i] = tk1->x[i];
			}
		}
		else
		{
			for (i = 0; i < n; i++)
				delta[i] -= tk1->y[i] * coeff * cosmo.Omega_ur * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i] / a;
		}

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);
	}

	if (a < 1. && cosmo.Omega_smg0> 0 && sim.fluid_flag == 1)
	{
    cout<<"ERROR: You cannot ask for class dark energy perturbations in Mercury!";
    if(parallel.isRoot())  cout << " \033[1;31m You cannot ask for class dark energy perturbations in Mercury! \033[0m" << endl;
    parallel.abortForce();
		// loadTransferFunctions(class_background, class_perturbs, class_spectra, tk1, tk2, "fld", sim.boxsize, (1. / a) - 1., cosmo.h
    // #ifdef HAVE_HICLASS
    // , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    // #endif
    // );
		// Omega_fld = cosmo.Omega_fld / pow(a, 3. * cosmo.w0_fld);
    //
		// if (delta == NULL)
		// {
		// 	n = tk1->size;
		// 	delta = (double *) malloc(n * sizeof(double));
		// 	k = (double *) malloc(n * sizeof(double));
    //
		// 	for (i = 0; i < n; i++)
		// 	{
		// 		delta[i] = -tk1->y[i] * coeff * Omega_fld * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i];
		// 		k[i] = tk1->x[i];
		// 	}
		// }
		// else
		// {
		// 	for (i = 0; i < n; i++)
		// 		delta[i] -= tk1->y[i] * coeff * Omega_fld * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i];
		// }

		// gsl_spline_free(tk1);
		// gsl_spline_free(tk2);
	}

	for (p = 0; p < cosmo.num_ncdm; p++)
	{
		if (a < 1. / (sim.z_switch_deltancdm[p] + 1.) && cosmo.Omega_ncdm[p] > 0)
		{
			sprintf(ncdm_name, "ncdm[%d]", p);
			loadTransferFunctions(class_background, class_perturbs, tk1, tk2, ncdm_name, sim.boxsize, (1. / a) - 1., cosmo.h
      #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
      , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
      #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
      , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
      #endif
      );
			rescale = bg_ncdm(a, cosmo, p);
			Omega_ncdm += rescale;

			if (delta == NULL)
			{
				n = tk1->size;
				delta = (double *) malloc(n * sizeof(double));
				k = (double *) malloc(n * sizeof(double));

				for (i = 0; i < n; i++)
				{
					delta[i] = -tk1->y[i] * coeff * rescale * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i];
					k[i] = tk1->x[i];
				}
			}
			else
			{
				for (i = 0; i < n; i++)
					delta[i] -= tk1->y[i] * coeff * rescale * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i];
			}

			gsl_spline_free(tk1);
			gsl_spline_free(tk2);
		}
	}

	if (n > 0)
	{
		if (sim.gr_flag == 0) // add gauge correction for N-body gauge
		{
      if(parallel.isRoot())  cout << "ERROR: You cannot have GR=0 in Mercury!"<<endl;
      parallel.abortForce();
			loadTransferFunctions(class_background, class_perturbs, tk1, tk2, "tot", sim.boxsize, (1. / a) - 1., cosmo.h
      #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
      , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
      #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
      , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
      #endif
      );
      rescale = Hconf(a, fourpiG,
				#ifdef HAVE_HICLASS_BG
					H_spline, acc
				#else
					cosmo
				#endif
				);

			for (i = 0; i < n; i++)
				delta[i] -= coeff * (4. * Omega_radi / a + 3. * Omega_ncdm + 3. * (1. + cosmo.w_smg) * Omega_fld) * rescale * M_PI * tk2->y[i] * sqrt(Pk_primordial(tk2->x[i] * cosmo.h / sim.boxsize, ic) / tk2->x[i]) / tk2->x[i] / tk2->x[i] / tk2->x[i];

			gsl_spline_free(tk1);
			gsl_spline_free(tk2);
		}

		tk1 = gsl_spline_alloc(gsl_interp_cspline, n);
		gsl_spline_init(tk1, k, delta, n);

		generateRealization(scalarFT, 0., tk1, (unsigned int) ic.seed, ic.flags & ICFLAG_KSPHERE);
		plan_source->execute(FFT_BACKWARD);

		gsl_spline_free(tk1);
		free(delta);
		free(k);

		for (x.first(); x.test(); x.next())
			source(x) += Omega_ncdm;
	}
}


//////////////////////////
// prepareFTchiLinear
//////////////////////////
// Description:
//   provides a (Fourier-space) realization of chi (generated by radiation and
//   non-cold species) from the linear transfer functions precomputed with CLASS
//
// Arguments:
//   class_background  CLASS structure that contains the background
//   class_perturbs    CLASS structure that contains the perturbations
//   class_spectra     CLASS structure that contains the spectra
//   scalarFT          reference to Fourier image of field; will contain the
//                     (Fourier image) of the realization
//   sim               simulation metadata structure
//   ic                settings for IC generation (contains the random seed)
//   cosmo             cosmological parameter structure
//   fourpiG           4 pi G (in code units)
//   a                 scale factor
//   coeff             multiplicative coefficient (default 1)
//
// Returns:
//
//////////////////////////

void prepareFTchiLinear(background & class_background, perturbs & class_perturbs, Field<Cplx> & scalarFT, metadata & sim, icsettings & ic, cosmology & cosmo, const double fourpiG, double a, double coeff = 1.)
{
	gsl_spline * tk1 = NULL;
	gsl_spline * tk2 = NULL;
	double * chi = NULL;
	int i;
	rKSite k(scalarFT.lattice());

  #ifdef HAVE_HICLASS_BG
  gsl_interp_accel * acc = gsl_interp_accel_alloc();
  //Background variables EFTevolution add as many as necessary
  gsl_spline * H_spline = NULL;
  gsl_spline * rho_smg_spline = NULL;
  gsl_spline * p_smg_spline = NULL;
  gsl_spline * rho_rad_spline = NULL;
  gsl_spline * rho_cdm_spline = NULL;
  gsl_spline * rho_b_spline = NULL;
  gsl_spline * rho_crit_spline = NULL;


  //add BG functions here
  loadBGFunctions(class_background, H_spline, "H [1/Mpc]", sim.z_in);
  loadBGFunctions(class_background, rho_smg_spline, "(.)rho_smg", sim.z_in);
  loadBGFunctions(class_background, p_smg_spline, "(.)p_smg", sim.z_in);
  loadBGFunctions(class_background, rho_rad_spline, "(.)rho_g", sim.z_in);
  loadBGFunctions(class_background, rho_cdm_spline, "(.)rho_cdm", sim.z_in);
  loadBGFunctions(class_background, rho_b_spline, "(.)rho_b", sim.z_in);
  loadBGFunctions(class_background, rho_crit_spline, "(.)rho_crit", sim.z_in);

  double Omega_smg_spl = gsl_spline_eval(rho_smg_spline, a, acc)/gsl_spline_eval(rho_crit_spline, a, acc);
  double Omega_rad_spl = gsl_spline_eval(rho_rad_spline, a, acc)/gsl_spline_eval(rho_crit_spline, a, acc);
  double Omega_m_spl = (gsl_spline_eval(rho_cdm_spline, a, acc)+gsl_spline_eval(rho_b_spline, a, acc))/gsl_spline_eval(rho_crit_spline, a, acc);
  double w_smg_spl = gsl_spline_eval(p_smg_spline, a, acc)/gsl_spline_eval(rho_smg_spline, a, acc);
  double HconfClass = gsl_spline_eval(H_spline, a, acc) * a; // H_hiclass * a (in hiclass unit)
  #else
  double HconfClass = Hconf_class( a, cosmo);
  #endif
  double Hc = Hconf(a, fourpiG,
  #ifdef HAVE_HICLASS_BG
    H_spline, acc
  #else
    cosmo
  #endif
  );


	loadTransferFunctions(class_background, class_perturbs, tk1, tk2, NULL, sim.boxsize, (1. / a) - 1., cosmo.h
  #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
  , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
  #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
  , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
  #endif
  );

	chi = (double *) malloc(tk1->size * sizeof(double));

	for (i = 0; i < tk1->size; i++)
		chi[i] = (tk2->y[i] - tk1->y[i]) * coeff * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i];

	if (sim.gr_flag == 0) // add gauge correction for N-body gauge
	{
		double * l1 = (double *) malloc(tk1->size * sizeof(double));
		double * l2 = (double *) malloc(tk1->size * sizeof(double));
		double * l3 = (double *) malloc(tk1->size * sizeof(double));
		double * l4 = (double *) malloc(tk1->size * sizeof(double));
		double * l5 = (double *) malloc(tk1->size * sizeof(double));

    double Hconf1 = Hconf(0.99 * a, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc
			#else
				cosmo
			#endif
			);
		double Hconf2 = Hconf(0.995 * a, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc
			#else
				cosmo
			#endif
			);
		double Hconf3 = Hconf(a, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc
			#else
				cosmo
			#endif
			);
		double Hconf4 = Hconf(1.005 * a, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc
			#else
				cosmo
			#endif
			);
		double Hconf5 = Hconf(1.01 * a, fourpiG,
			#ifdef HAVE_HICLASS_BG
				H_spline, acc
			#else
				cosmo
			#endif
			);


		for (i = 0; i < tk1->size; i++)
			l3[i] = -tk1->y[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, NULL, sim.boxsize, (1. / (1.005 * a)) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );

		for (i = 0; i < tk1->size; i++)
			l4[i] = -tk1->y[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, "tot", sim.boxsize, (1. / (1.005 * a)) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );

		for (i = 0; i < tk1->size; i++)
			l4[i] -= tk2->y[i] * Hconf4 / tk2->x[i] / tk2->x[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, NULL, sim.boxsize, (1. / (1.01 * a)) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );

		for (i = 0; i < tk1->size; i++)
			l5[i] = -tk1->y[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, "tot", sim.boxsize, (1. / (1.01 * a)) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );


		for (i = 0; i < tk1->size; i++)
			l5[i] -= tk2->y[i] * Hconf5 / tk2->x[i] / tk2->x[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, NULL, sim.boxsize, (1. / (0.995 * a)) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );

		for (i = 0; i < tk1->size; i++)
			l2[i] = -tk1->y[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, "tot", sim.boxsize, (1. / (0.995 * a)) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );

		for (i = 0; i < tk1->size; i++)
			l2[i] -= tk2->y[i] * Hconf2 / tk2->x[i] / tk2->x[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, NULL, sim.boxsize, (1. / (0.99 * a)) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );

		for (i = 0; i < tk1->size; i++)
			l1[i] = -tk1->y[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, "tot", sim.boxsize, (1. / (0.99 * a)) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );

		for (i = 0; i < tk1->size; i++)
			l1[i] -= tk2->y[i] * Hconf1 / tk2->x[i] / tk2->x[i];

		gsl_spline_free(tk1);
		gsl_spline_free(tk2);

		loadTransferFunctions(class_background, class_perturbs, tk1, tk2, "tot", sim.boxsize, (1. / a) - 1., cosmo.h
    #if defined(HAVE_HICLASS) && !defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m(a, cosmo), Omega_rad(a, cosmo), Omega_mg(a, cosmo), cosmo.w_smg
    #elif  defined(HAVE_HICLASS) && defined(HAVE_HICLASS_BG)
    , HconfClass, Omega_m_spl, Omega_smg_spl, Omega_rad_spl, w_smg_spl
    #endif
    );

		for (i = 0; i < tk1->size; i++)
			l3[i] -= tk2->y[i] * Hconf3 / tk2->x[i] / tk2->x[i];

		Hconf1 = (8.0802 * Hconf4 - 7.9202 * Hconf2 - 1.0201 * Hconf5 + 0.9801 * Hconf1) / 12.;

		for (i = 0; i < tk1->size; i++)
			chi[i] += 10000. * Hconf3 * (Hconf1 * (8. * l4[i] - 8. * l2[i] - l5[i] + l1[i]) + Hconf3 * (16. * l4[i] + 16. * l2[i] - 30. * l3[i] - l5[i] - l1[i])) * M_PI * sqrt(Pk_primordial(tk1->x[i] * cosmo.h / sim.boxsize, ic) / tk1->x[i]) / tk1->x[i] / tk1->x[i] / tk1->x[i];

		free(l1);
		free(l2);
		free(l3);
		free(l4);
		free(l5);
	}

	gsl_spline_free(tk2);
	tk2 = gsl_spline_alloc(gsl_interp_cspline, tk1->size);
	gsl_spline_init(tk2, tk1->x, chi, tk1->size);

	generateRealization(scalarFT, 0., tk2, (unsigned int) ic.seed, ic.flags & ICFLAG_KSPHERE, 0);

	gsl_spline_free(tk1);
	gsl_spline_free(tk2);
	free(chi);
}
#endif

#ifdef HAVE_HICLASS_BG

void prepareDeltaSMGHiClass(
    background & class_background,
    perturbs & class_perturbs,
    Field<Real> & delta_smg_hiclass,
    Field<Cplx> & delta_smg_hiclassFT,
    PlanFFT<Cplx> & plan_delta_smg_hiclass,
    metadata & sim,
    icsettings & ic,
    cosmology & cosmo,
    const double fourpiG,
    const double a,
    gsl_spline * H_spline,
    gsl_spline * rho_smg_spline,
    gsl_spline * p_smg_spline,
    gsl_spline * rho_g_spline,
    gsl_spline * rho_ur_spline,
    gsl_spline * rho_cdm_spline,
    gsl_spline * rho_b_spline,
    gsl_spline * rho_crit_spline,
    gsl_interp_accel * acc
)
{
    gsl_spline * tk_delta_smg = NULL;
    gsl_spline * tk_dummy = NULL;
    gsl_spline * tk_realization = NULL;

    double * k = NULL;
    double * realization_transfer = NULL;

    const double z = 1.0 / a - 1.0;

    const double HconfClass =
        a * gsl_spline_eval(H_spline, a, acc);

    const double rho_crit =
        gsl_spline_eval(rho_crit_spline, a, acc);

    const double rho_m =
        gsl_spline_eval(rho_cdm_spline, a, acc)
        + gsl_spline_eval(rho_b_spline, a, acc);

    const double rho_rad =
        gsl_spline_eval(rho_g_spline, a, acc)
        + gsl_spline_eval(rho_ur_spline, a, acc);

    const double rho_smg =
        gsl_spline_eval(rho_smg_spline, a, acc);

    const double p_smg =
        gsl_spline_eval(p_smg_spline, a, acc);

    const double Omega_m_spl =
        rho_m / rho_crit;

    const double Omega_rad_spl =
        rho_rad / rho_crit;

    const double Omega_smg_spl =
        rho_smg / rho_crit;

    double w_smg_spl = 0.0;

    if (fabs(rho_smg) > 0.0)
    {
        w_smg_spl =
            p_smg / rho_smg;
    }

    /*
     * Read the direct Newtonian-gauge linear density contrast:
     *
     *     d_smg_newt(k,z)
     */
    loadTransferFunctions(
        class_background,
        class_perturbs,
        tk_delta_smg,
        tk_dummy,
        "smg_newt",
        sim.boxsize,
        z,
        cosmo.h,
        HconfClass,
        Omega_m_spl,
        Omega_smg_spl,
        Omega_rad_spl,
        w_smg_spl
    );

    const int n = tk_delta_smg->size;

    k =
        (double *) malloc(
            n * sizeof(double)
        );

    realization_transfer =
        (double *) malloc(
            n * sizeof(double)
        );

    if (
        k == NULL
        || realization_transfer == NULL
    )
    {
        COUT
            << COLORTEXT_RED
            << " error: allocation failed in "
            << "prepareDeltaSMGHiClass!"
            << COLORTEXT_RESET
            << endl;

        parallel.abortForce();
    }

    for (int i = 0; i < n; i++)
    {
        k[i] = tk_delta_smg->x[i];

        /*
         * Convert the hi_class transfer function into the
         * realization convention used by the code.
         *
         * The resulting real-space field is dimensionless
         * delta_smg, not delta-rho and not T00_smg.
         */
        realization_transfer[i] =
            -M_PI
            * tk_delta_smg->y[i]
            * sqrt(
                Pk_primordial(
                    tk_delta_smg->x[i]
                    * cosmo.h
                    / sim.boxsize,
                    ic
                )
                / tk_delta_smg->x[i]
            )
            / tk_delta_smg->x[i];
    }

    tk_realization =
        gsl_spline_alloc(
            gsl_interp_cspline,
            n
        );

    gsl_spline_init(
        tk_realization,
        k,
        realization_transfer,
        n
    );

    /*
     * Use exactly the same random seed as all other initial
     * realizations, ensuring identical random phases.
     */
    generateRealization(
        delta_smg_hiclassFT,
        0.0,
        tk_realization,
        (unsigned int) ic.seed,
        ic.flags & ICFLAG_KSPHERE
    );

    plan_delta_smg_hiclass.execute(
        FFT_BACKWARD
    );

    delta_smg_hiclass.updateHalo();

    gsl_spline_free(tk_delta_smg);
    gsl_spline_free(tk_dummy);
    gsl_spline_free(tk_realization);

    free(k);
    free(realization_transfer);
}

#endif


#endif

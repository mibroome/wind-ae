.. _windsoln_variables:

Solution Variables
=====================

Quick reference for the variables of a loaded solution, ``sim.windsoln`` (:ref:`windsoln`).
Units are cgs unless stated. Radii stored as attributes (``R_sp``, ``R_cori``, etc.) are in units of
:math:`R_p`. Boundary conditions and a few inputs are stored in the C code's normalized units; multiply
by ``sim.windsoln.scales_dict['<var>']`` to convert to cgs.

Many entries are only populated after the post-facto calculations (``sim.windsoln.add_user_vars()``,
run automatically by ``load_planet()`` and ``run_wind()`` unless ``calc_postfacto=False``). Those marked
(*outward*) also need the solution to be integrated past the sonic point.

.. contents:: On this page
   :local:
   :depth: 1

Key outputs
-----------

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Variable
     - Name
     - Units
     - Description
   * - ``sim.windsoln.Mdot``
     - Mass loss rate
     - g/s
     - Substellar mass flux at the sonic point, :math:`4\pi r^2\rho v`, multiplied by 0.3 to approximate
       spherical geometry and horizontal heat redistribution (Murray-Clay et al. 2009).
   * - ``sim.windsoln.string_Mdot``
     - Mass loss rate (string)
     - g/s
     - ``Mdot`` formatted as ``'%.2e'``, for plot labels.
   * - ``sim.windsoln.R_sp``
     - Sonic point radius
     - :math:`R_p`
     - Critical (sonic) point of the Parker wind, ``Rmin + z``.
   * - ``sim.windsoln.v_crit``
     - Sonic point velocity
     - cm/s
     - Velocity at the sonic point.
   * - ``sim.windsoln.R_launch``
     - Wind launch radius
     - :math:`R_p`
     - First radius where photoionization heating exceeds PdV cooling.
   * - ``sim.windsoln.R_XUV``
     - XUV radius (legacy)
     - :math:`R_p`
     - Same as ``R_launch``; kept for older notebooks.
   * - ``sim.windsoln.R_absorb``
     - Absorption radius
     - :math:`R_p`
     - Flux-weighted mean :math:`\tau(\lambda)=1` radius over the spectrum.
   * - ``sim.windsoln.F_absorbed``
     - Absorbed flux
     - erg/s/cm\ :sup:`2`
     - Flux in bins between the lowest ionization potential and the highest energy whose
       :math:`\tau=1` surface lies inside the simulation.
   * - ``sim.windsoln.eff``
     - Heating efficiency
     - --
     - Radially integrated photoionization heating divided by ``F_absorbed``.
   * - ``sim.windsoln.v_inf``
     - Terminal velocity
     - cm/s
     - Velocity at infinity for an isolated (rogue) planet from the Bernoulli constant; 0 if unbound.
   * - ``sim.windsoln.metallicity``
     - Metallicity
     - :math:`Z_\odot`
     - Current metallicity as a multiple of solar (``current_metallicity()``).

Planet and star
---------------

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Variable
     - Name
     - Units
     - Description
   * - ``sim.windsoln.Mp``
     - Planet mass
     - g
     -
   * - ``sim.windsoln.Rp``
     - Planet radius
     - cm
     - Optical (slant-path :math:`\tau=1`) radius; unit of all normalized radii.
   * - ``sim.windsoln.Mstar``
     - Stellar mass
     - g
     -
   * - ``sim.windsoln.semimajor``
     - Semimajor axis
     - cm
     -
   * - ``sim.windsoln.semimajor_normed``
     - Semimajor axis
     - :math:`R_p`
     -
   * - ``sim.windsoln.Ftot``
     - Total ionizing flux
     - erg/s/cm\ :sup:`2`
     - Flux at the planet integrated over the whole loaded spectrum (not only 13.6--2000 eV;
       see ``calc_F_XUV()``).
   * - ``sim.windsoln.Lstar``
     - Stellar bolometric luminosity
     - erg/s
     - Sets the bolometric heating/cooling and skin temperature.
   * - ``sim.windsoln.g``
     - Surface gravity
     - cm/s\ :sup:`2`
     - :math:`GM_p/R_p^2`.
   * - ``sim.windsoln.v_esc``
     - Escape velocity
     - cm/s
     - :math:`\sqrt{2GM_p/R_p}`.
   * - ``sim.windsoln.Omega``
     - Orbital angular frequency
     - rad/s
     - :math:`\sqrt{G(M_p+M_*)/a^3}`.
   * - ``sim.windsoln.R_hill``
     - Hill radius
     - :math:`R_p`
     -
   * - ``sim.windsoln.R_roche``
     - Roche lobe (L1) radius
     - :math:`R_p`
     - Set by ``calc_roche_lobe()`` (*outward*).
   * - ``sim.windsoln.R_cori``
     - Coriolis radius
     - :math:`R_p`
     - Radius at which the Coriolis force deflects the streamline by 1 radian (*outward*). Target of
       ``converge_Rmax()``.
   * - ``sim.windsoln.R_bolo``
     - Bolometric sonic point
     - :math:`R_p`
     - Sonic point of an isothermal wind at the skin temperature, for comparison with core-powered
       mass loss.
   * - ``sim.windsoln.R_exo``
     - Exobase radius
     - :math:`R_p`
     - Where the H Knudsen number reaches 1 (``calc_R_exo()``); NaN if outside the domain (*outward*).
   * - ``sim.windsoln.Kn_hb_crit``, ``Kn_Co_crit``
     - Knudsen numbers at sonic point
     - --
     - Hard-body and Coulomb H Knudsen numbers at the sonic point (*outward*).
   * - ``sim.windsoln.Jeans_param``, ``Mdot_Jeans``
     - Jeans parameter, Jeans escape rate
     - --, g/s
     - Deprecated; only set by ``calc_Jeans()``.

Composition and physics
-----------------------

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Variable
     - Name
     - Units
     - Description
   * - ``sim.windsoln.species_list``
     - Species
     - --
     - Species in the simulation, e.g. ``['HI','HeI','CI','CII']``. Also ``species_list_spaced``
       (``'H I'``) and ``species_list_unspaced`` (``'HI'``); ``species`` is the spaced list.
   * - ``sim.windsoln.element_list``
     - Elements
     - --
     - Element of each species (``'H'``, ``'He'``, ...).
   * - ``sim.windsoln.nspecies``
     - Number of species
     - --
     -
   * - ``sim.windsoln.HX``
     - Mass fractions
     - --
     - Mass fraction of each species' element. Unique elements sum to 1.
   * - ``sim.windsoln.atomic_masses``
     - Atomic masses
     - g
     -
   * - ``sim.windsoln.ion_pot``
     - Ionization potentials
     - erg
     - Of the lowest ionization state of each species.
   * - ``sim.windsoln.chain_parent``
     - Ionization chain parent
     - --
     - Index of the next-lower ionization state of the same element (e.g. CI for CII), or -1.
   * - ``sim.windsoln.molec_adjust``
     - Molecular mean weight
     - :math:`m_H`
     - Mean molecular weight below the wind (2.3 for H\ :sub:`2`/He).
   * - ``sim.windsoln.kappa_opt``, ``kappa_IR``
     - Optical and IR opacities
     - cm\ :sup:`2`/g
     - Used for bolometric heating/cooling and the base boundary conditions.
   * - ``sim.windsoln.gamma``
     - Adiabatic index
     - --
     - Default 5/3.
   * - ``sim.windsoln.alpha``
     - Recombination coefficients
     - cm\ :sup:`3`/s
     - Array [radius, species] (Case A).

Boundary conditions
-------------------

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Variable
     - Name
     - Units
     - Description
   * - ``sim.windsoln.Rmin``, ``Rmax``
     - Domain bounds
     - :math:`R_p`
     - Base and outer edge of the simulation.
   * - ``sim.windsoln.rho_rmin``
     - Base density
     - ``scales_dict['rho']`` (:math:`10^{-15}` g/cm\ :sup:`3`)
     -
   * - ``sim.windsoln.T_rmin``
     - Base temperature
     - ``scales_dict['T']`` (:math:`10^4` K)
     -
   * - ``sim.windsoln.Ys_rmin``
     - Base neutral fractions
     - --
     - Per species. 1 unless the species is ionized at the base (``converge_Ys_rmin()``).
   * - ``sim.windsoln.Ncol_sp``
     - Sonic point column densities
     - ``scales_dict['Ncol_HI']`` (:math:`10^{17}` cm\ :sup:`-2`)
     - Column density of each species from the sonic point outward (``converge_Ncol_sp()``).
   * - ``sim.windsoln.erf_drop``
     - Molecular-to-atomic transition
     - normalized
     - [velocity of the drop, width] of the erfc that turns off the molecular layer and bolometric
       heating/cooling (``converge_mol_atomic_transition()``).
   * - ``sim.windsoln.smoothing_erf``, ``smoothing_erf_mu``
     - Transition profiles
     - --
     - The erfc above vs. radius (1 = molecular), for bolometric terms and for :math:`\mu`
       (the latter scaled by ``molec_layer``).
   * - ``sim.windsoln.drop_index``, ``crit_index``, ``rmin_index``, ``exo_index``
     - Grid indices
     - --
     - Indices of ``R_launch``, the sonic point, ``Rmin`` and ``R_exo`` in ``soln``.

Flags and solver settings
-------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Variable
     - Name
     - Units
     - Description
   * - ``sim.windsoln.integrate_outward``
     - Outward integration
     - 0/1
     - Integrate past the sonic point to ``Rmax``.
   * - ``sim.windsoln.tidalforce``
     - Tidal gravity
     - 0--1
     - Scales the stellar tidal term.
   * - ``sim.windsoln.linecool``
     - Line cooling
     - 0/1
     - Lyman-:math:`\alpha` and metal line cooling.
   * - ``sim.windsoln.bolo_heat_cool``
     - Bolometric heating/cooling
     - 0--1
     - Scales the bolometric terms below the wind.
   * - ``sim.windsoln.conduction``
     - Conduction
     - 0/1
     -
   * - ``sim.windsoln.recombo_cool``
     - Recombination cooling
     - 0/1
     - ``turn_on_recombo_cool()`` / ``turn_off_recombo_cool()``.
   * - ``sim.windsoln.free_free_cool``
     - Free-free cooling
     - 0/1
     - ``turn_on_freefree_cool()`` / ``turn_off_freefree_cool()``.
   * - ``sim.windsoln.molec_layer``
     - Molecular layer
     - 0--1
     - Scales the :math:`\mu` transition independently of ``bolo_heat_cool``.
   * - ``sim.windsoln.breezeparam``
     - Breeze parameter
     - --
     - :math:`v/c_s` imposed at the critical point (1 = transonic wind).
   * - ``sim.windsoln.rapidity``, ``erfn``, ``mach_limit``
     - Sonic point smoothing
     - --
     - Control how the equations are regularized near Mach 1.
   * - ``planet_tuple``, ``physics_tuple``, ``bcs_tuple``, ``flags_tuple``, ``tech_tuple``, ``spectrum_tuple``, ``add_tuple``
     - Input tuples
     - --
     - The inputs above, grouped as passed to ``sim.inputs.write_*()``.

Spectrum
--------

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Variable
     - Name
     - Units
     - Description
   * - ``sim.windsoln.npts``
     - Spectral bins
     - --
     -
   * - ``sim.windsoln.E_wl``
     - Bin energies
     - erg
     -
   * - ``sim.windsoln.wl_cm``
     - Bin wavelengths
     - cm
     -
   * - ``sim.windsoln.wPhi_wl``
     - Photon weights
     - 1/erg
     - Photon number flux per bin divided by ``Ftot``; :math:`\sum E\,w\Phi = 1`.
   * - ``sim.windsoln.F_wl``
     - Flux per bin
     - erg/s/cm\ :sup:`2`
     - ``E_wl * wPhi_wl * Ftot``.
   * - ``sim.windsoln.sigma_wl``
     - Cross sections
     - cm\ :sup:`2`
     - Array [bin, species].
   * - ``sim.windsoln.sim_spectrum``
     - Spectrum table
     - --
     - DataFrame with columns ``E``, ``wPhi``, ``sigma_<species>``.
   * - ``sim.windsoln.spec_kind``
     - Spectrum kind
     - --
     - ``'full'`` (multifrequency) or ``'mono'``.
   * - ``sim.windsoln.spec_src_file``, ``spec_date``
     - Source spectrum
     - --
     - ``'scaled-solar'`` (FISM2, with its date) or a user spectrum file name.
   * - ``sim.windsoln.spec_window``, ``spec_resolved``, ``spec_normalized``
     - Spectral ranges
     - cm
     - Wavelength bounds of the binned, resolved and normalized ranges.
   * - ``sim.windsoln.taus``
     - Optical depths
     - --
     - Array [radius, bin].

Ionization and heating arrays
-----------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Variable
     - Name
     - Units
     - Description
   * - ``sim.windsoln.primary_ion_rate``
     - Primary ionization rate
     - cm\ :sup:`-3` s\ :sup:`-1`
     - Array [radius, species].
   * - ``sim.windsoln.secondary_ion_rate``
     - Secondary ionization rate
     - cm\ :sup:`-3` s\ :sup:`-1`
     - Ionizations by photoelectrons (Shull & van Steenberg 1985; Dere 2007), array [radius, species].
   * - ``sim.windsoln.heat_rate_no_2nd``
     - Heating without secondaries
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - Heating if all photoelectron energy went into heat, array [radius, species].
   * - ``sim.windsoln.frac_in_heat``
     - Heating fraction
     - --
     - Fraction of photoelectron energy that goes into heat vs. radius.

Solution columns (``sim.windsoln.soln[...]``)
---------------------------------------------

All are functions of radius. ``sim.windsoln.soln_norm`` holds the solver's columns (the first block below)
in normalized units.

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Column
     - Name
     - Units
     - Description
   * - ``'r'``, ``'z'``, ``'q'``
     - Radius, grid
     - cm, cm, --
     - :math:`r = R_{min} + qz`; :math:`q=1` at the sonic point.
   * - ``'rho'``
     - Mass density
     - g/cm\ :sup:`3`
     -
   * - ``'v'``
     - Velocity
     - cm/s
     -
   * - ``'T'``
     - Temperature
     - K
     -
   * - ``'Ys_HI'``, ...
     - Neutral fraction
     - --
     - Fraction of the species' sub-pool in this (lower) state; for a chain such as CI/CII, ``Ys_CII``
       is the fraction of ionized carbon that is C II.
   * - ``'Ncol_HI'``, ...
     - Column density
     - cm\ :sup:`-2`
     - Of the absorbing state, integrated outward.
   * - ``'dTdr'``, ``'Fp'``
     - Temperature gradient, conductive flux
     - K/cm, erg/s/cm\ :sup:`2`
     - From the solver; nonzero when conduction is on.
   * - ``'n_H'``, ``'n_HI'``, ``'n_HII'``, ...
     - Number densities
     - cm\ :sup:`-3`
     - Total, neutral and ionized density for each element; ``'n_e'`` electrons; ``'n_tot'`` all
       atoms and ions.
   * - ``'mu'``
     - Mean molecular weight
     - g
     - Including the molecular layer below the wind.
   * - ``'P'``
     - Gas pressure
     - barye
     -
   * - ``'ram'``
     - Total pressure
     - barye
     - Ram plus thermal pressure, :math:`\rho v^2/2 + P`.
   * - ``'cs'``, ``'Mach'``
     - Sound speed, Mach number
     - cm/s, --
     - Adiabatic sound speed.
   * - ``'Hsc'``
     - Pressure scale height
     - cm
     -
   * - ``'heat_ion'``
     - Photoionization heating
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - Total; per species in ``'heating_rate_HI'``, etc.
   * - ``'heat_no2nd'``
     - Heating without secondaries
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - Diagnostic.
   * - ``'ion_rate_HI'``, ...
     - Ionization rate
     - cm\ :sup:`-3` s\ :sup:`-1`
     - Primary + secondary.
   * - ``'euv_ion_rate_HI'``, ...
     - Photoionization rate per neutral
     - s\ :sup:`-1`
     - :math:`\sum\sigma\Phi e^{-\tau}`, primary only.
   * - ``'recomb_HI'``, ``'advec_HI'``, ...
     - Recombination, advection rates
     - cm\ :sup:`-3` s\ :sup:`-1`
     - The other terms of ionization balance.
   * - ``'cool_lyman'``
     - Lyman-:math:`\alpha` cooling
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - Negative = cooling (as for all ``cool_`` columns).
   * - ``'cool_CII_2326A'``, ...
     - Metal line cooling
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - One column per line, ``cool_<ion>_<wavelength>A``.
   * - ``'cool_rec'``, ``'cool_free'``, ``'cool_cond'``
     - Recombination, free-free, conductive cooling
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - Computed always; in the energy equation only if the flag is on. ``'cond_coeff'`` is the
       conductivity (erg s\ :sup:`-1` cm\ :sup:`-1` K\ :sup:`-1`).
   * - ``'boloheat'``, ``'bolocool'``
     - Bolometric heating, cooling
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - Also ``'heat_bolo'``, ``'cool_bolo'``.
   * - ``'cool_PdV'``
     - PdV cooling
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - Work done by expansion.
   * - ``'heat_advect'``
     - Advective heating/cooling
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - :math:`-\rho v\, de/dr`, with ``'e_therm'`` the specific thermal energy (erg/g).
   * - ``'cool_grav'``
     - Gravitational work
     - erg cm\ :sup:`-3` s\ :sup:`-1`
     - Diagnostic only; not part of the energy equation.
   * - ``'cum_heat'``
     - Cumulative heating
     - erg/g
     - :math:`\int (\Gamma_{ion}+\Lambda_{Ly\alpha})/(\rho v)\,dr` from the base.
   * - ``'bern'``, ``'bern_isen'``, ``'bern_rogue'``
     - Bernoulli constants
     - erg/g
     - With heating, isentropic, and without tidal gravity. Parts: ``'sp_kinetic'``,
       ``'sp_enthalpy'``, ``'sp_grav'``.
   * - ``'DlnP'``
     - Pressure scale length
     - cm
     - :math:`-(d\ln P/dr)^{-1}`.
   * - ``'mfp_hb'``, ``'mfp_Co'``, ``'mfp_mx'``
     - Mean free paths
     - cm
     - Hard-body (H I), Coulomb (H II), and mixed.
   * - ``'Kn_hb_HI'``, ``'Kn_Co_HI'``, ``'Kn_mx_HI'``
     - Knudsen numbers
     - --
     - Mean free path / ``DlnP``.
   * - ``'ad_prof'``, ``'static_prof'``, ``'static_rho'``, ``'static_P'``, ``'static_T'``
     - Hydrostatic comparison
     - --, --, g/cm\ :sup:`3`, barye, K
     - Adiabatic hydrostatic atmosphere from the base, for comparison.
   * - ``'del_ad'``, ``'Gamma_2'``, ``'Gamma_3'``
     - Adiabatic exponents
     - --
     - Including H ionization.

Fits and streamline (*outward*)
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 22 12 44

   * - Variable
     - Name
     - Units
     - Description
   * - ``sim.windsoln.v_fit``, ``T_fit``, ``mu_fit``
     - Profile splines
     - cm/s, K, g
     - Functions of radius in :math:`R_p`.
   * - ``sim.windsoln.stream_time``
     - Flow time
     - s
     - Spline of time along the streamline vs. radius in :math:`R_p`.
   * - ``sim.windsoln.cori_pos``, ``cori_vel``
     - Coriolis streamline
     - --
     - Position and velocity of the deflected streamline used for ``R_cori``.

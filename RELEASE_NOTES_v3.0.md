# Wind-AE v3.0 release notes

**Re-converge solutions saved with earlier versions.** Load them and call `run_wind()`. The physics changes below mean that old solutions are not solutions of v3.0. The new energy-balance warning tells you when a loaded solution is out of date.

## Physics changes
- **Photoionization rates:** the primary ionization and heating rates no longer include the opacity-fraction factor $\epsilon_s$ of Broome et al. (2025) Eq. 9. It double-counted absorption by competing species, since $e^{-\tau}$ already accounts for it. Heating and mass-loss rates go up wherever several species absorb at the same energies, e.g., H/He above 24.6 eV.
- **Secondary ionizations:** a photoelectron's ionizing energy is now shared among target species in proportion to $n_m R_m(E_0)$, summed over the targets.
- **Inner-shell X-ray cross sections:** K- and L-shell cross sections and edges for all ions up to Zn now come from Verner & Yakovlev (1995), via CLOUDY's `phfit.dat`. They replace the Band et al. (1990) K-shell fits. L-shell absorption (e.g., Mg, Si, S, Fe between ~50 eV and the K edge) was previously missing. All inner-shell edges are now spectral bin edges.
- **Smoothed spectrum:** each bin is renormalized to the photon number and energy of the unsmoothed spectrum in that bin, as described in Broome et al. (2025) App. E. Previously the smoothing could lose several percent of the flux when there were many narrow bins.
- **FUV spectra:** photons below 13.6 eV can ionize metals (e.g., Mg I, C I) down to the base of the simulation. The new `converge_Ys_rmin()` sets their base neutral fractions to photoionization equilibrium. Without it, a fixed base value of 1 caused a point-to-point oscillation in the neutral fraction near the base.
- **Tidal gravity:** fixed a sign error in the tidal gravity term of the sonic (critical) point condition.
- **Sonic point:** `R_sp` is now `Rmin + z`. It was previously underestimated by `Rmin - 1`.

## New features
- **Solar spectra included:** the FISM2 solar spectra (2009-01-01 by default, plus 2002-01-01 and 1992-07-30, 0.05-190 nm) ship with Wind-AE. The LISIRD download and the `requests`, `pyarrow`, `fastparquet` and `datetime` dependencies are gone.
- **Energy-balance check:** `sim.windsoln.energy_balance()` raises an `EnergyBalanceWarning` if the post-facto heating and cooling terms don't sum to zero. `sim.windsoln.check_neutral_fractions()` warns about negative neutral fractions. `tests/test_energy_balance.py` also fails if a heating/cooling term is added to the C code (`get_spQ()`) without updating the post-facto calculation.
- **Cooling switches:** `turn_on/off_recombo_cool()` and `turn_on/off_freefree_cool()` turn recombination and free-free cooling on or off.
- **Set inputs by name:** `sim.set_inputs(Rmax=10, T_rmin=1500)` updates any input parameter by name, in cgs units, without editing the input tuples by index. `sim.get_input()` returns the current values.
- **Other new functions:**
  - `sim.windsoln.calc_F_XUV()` returns the flux over any energy range. Recall that `Ftot` is integrated over the whole loaded spectrum.
  - `sim.conference_mode()` gives quick estimates for a new planet.
- **Polishing:** `polish_bcs()` sets the base neutral fractions as its last step and reports them in its summary.
- **Documentation:** a new docs page tabulates every `sim.windsoln` variable with its units.

## Fixes
- **Post-facto line cooling:** C III and O III line cooling were missing from the post-facto calculation (they were in the C code). The post-facto calculation now uses the same emitters as the C code.
- **Return codes:**
  - `run_wind()` returns 4 only when the outward integration fails.
  - `polish_bcs()` now labels base boundary conditions "Failed" whenever it counts them as failed.
  - Results of `converge_Ys_rmin()` are now passed back to the caller.
- **Convergence:** fixes to `converge_Ncol_sp()`, `ramp_rho_rmin()`, `ramp_metallicity()`, `ramp_molec_adjust()` and the loop limits in `turn_off_tidal_grav()` and `integrate_out()`. Also fixed a `KeyError` in `find_self_consistent_Ncol()` when the domain ended at the sonic point.
- **Spectrum binning:** fixes for edges near the window bounds and for edges outside the spectrum's range.
- **Rate caching:** the C rate cache now also checks the neutral fractions, not just the column densities.
- **Minor fixes:** scale height (`Hsc`), unit conversion in `norm_spec_range`, EUV limits in `format_user_spectrum()`, and metallicities below solar in `metals.py`.
- **API:** `add_metals()` and `ramp_spectrum()` keep their full signatures, so editors show their arguments.

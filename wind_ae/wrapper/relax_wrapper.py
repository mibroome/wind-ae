#!/usr/bin/env python3
"""
relax_wrapper.py:
    Contains the class for wrapping the relaxation code. Handles loading, saving, running, and converging boundary conditions for the relaxation simulations. 
    The goal is find the solution of interest to the end-user and automate the choices one must make to be intelligently picked and consistent, i.e., the boundary conditions and ramping thru parameter space.
    Handling of the solution is done by the other major class wind_solution found in wind_ae/wrapper/wrapper_utils/windsoln.py.
"""

import os
import shutil
import tempfile
import numpy as np
import matplotlib.pyplot as plt
from subprocess import Popen, PIPE, STDOUT
from scipy.interpolate import CubicSpline 
import scipy.interpolate as si 
from scipy.optimize import fsolve
from os.path import exists
import math
import sys
from IPython import display
from scipy.interpolate import CubicSpline
from scipy.special import exp1

from wind_ae.wrapper.wrapper_utils import constants as const
from wind_ae.wrapper.wrapper_utils.system import system
from wind_ae.wrapper.wrapper_utils.physics import physics
from wind_ae.wrapper.wrapper_utils.inputs import input_handler
from wind_ae.wrapper.wrapper_utils.windsoln import wind_solution
from wind_ae.wrapper.wrapper_utils.plots import four_panel_plot, six_panel_plot, energy_plot
from wind_ae.wrapper.wrapper_utils.plots import quick_plot
from wind_ae.wrapper.wrapper_utils.metals import metal_class
from wind_ae.wrapper.wrapper_utils.spectrum import spectrum
import wind_ae.McAstro.atoms.atomic_species as McAtom
import pandas as pd
import time
import importlib.resources as pkg_resources


class wind_simulation:
    path = str(pkg_resources.files('wind_ae'))+'/'

    def __init__(self, csv_file=None, name='Init. Planet',
                 expedite=True, workdir=None):
        # Package path — read-only: binary, src/, McAstro/, static data
        self.path = str(pkg_resources.files('wind_ae'))+'/'

        # Workdir — writable: inputs/, saves/
        # If workdir=None, auto-create an isolated temp directory so that
        # multiple wind_simulation instances (e.g., separate notebooks or
        # parallel workers) never share the same inputs/ and saves/.
        # If workdir is given explicitly, use it as-is (caller manages lifetime).
        if workdir is None:
            self.workdir = tempfile.mkdtemp(prefix=f'wae_{os.getpid()}_')
            self._owns_workdir = True   # we created it, we clean it up
        else:
            self.workdir = str(workdir).rstrip('/')
            self._owns_workdir = False  # caller manages lifetime
        os.makedirs(os.path.join(self.workdir, 'inputs'),  exist_ok=True)
        os.makedirs(os.path.join(self.workdir, 'saves'),   exist_ok=True)
        os.makedirs(os.path.join(self.workdir, 'outputs'), exist_ok=True)
        # Shorthand for string-concatenated paths
        self.wpath = self.workdir + '/'

        self.last_print_rastered = False
        self.strat_kappa = 1e-2
        self.inputs = input_handler(workdir=self.workdir)
        self.first_print = True
        self.skip = False
        self.static_bcs = False
        self.df = pd.read_csv(pkg_resources.files('wind_ae.wrapper.wrapper_utils').joinpath('dere_table29.dat'),
                              sep=r'\s+', names=list(range(45)))  
        self.df = self.df.rename(columns={0:'Z', 1:'Ion', 2:'NS', 3:'I', 4:'Tmin'})
        self.clear = 100*' '+'\n'
        self.try_turning_off = True
        self._staged_inputs = {} # input tuples written by set_inputs() but not yet run
#         self.width_factor = 1

    # ------------------------------------------------------------------
    # Context-manager support — automatic workdir cleanup on exit.
    # Usage (interactive / notebook):
    #   with wind_sim() as sim:
    #       sim.load_planet('saves/seed.csv')
    #       sim.run_wind()
    #       sim.save_planet('saves/output.csv')
    # ------------------------------------------------------------------
    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.cleanup()
        return False   # do not suppress exceptions

    def cleanup(self):
        """
        Remove the workdir (inputs/ + saves/) owned by this instance.
        Only acts when the workdir was auto-created (workdir=None at init).
        Safe to call multiple times.
        """
        if self._owns_workdir and os.path.exists(self.workdir):
            shutil.rmtree(self.workdir, ignore_errors=True)

    def where(self):
        """Print the working directory for this instance.
        Useful for debugging: ls -a sim.workdir to inspect inputs/ manually.
        """
        print(f'workdir: {self.workdir}')
        print(f'  inputs/: {os.listdir(os.path.join(self.workdir, "inputs"))}')
        saves = os.listdir(os.path.join(self.workdir, "saves"))
        print(f'  saves/:  {saves}')

    def _raster_print(self,msg,end='', pad=130):
        print('\r'+msg + ' '*(pad - len(msg)), end=end)
        self.last_print_rastered = True
        return
    def _normal_print(self,msg):
        if self.last_print_rastered:
            print('\n'+msg+self.clear)
        else:
            print(msg+self.clear)
        self.last_print_rastered = False
        return
        
    # def load_nonexpedited(self, csv_file=None):
    #     if csv_file is None:
    #         csv_file = self.last_load
    #     self.windsoln = wind_solution(file=csv_file,calc_postfacto=True)
    #     return


    def load_uservars(self, csv_file=None, expedite=False):
        """
        Loads all user variables for plotting and analysis. Does not rewrite input parameter files, so can be run concurrently with simulations.

        Args:
            csv_file (str, optional): Path to the csv file containing the planet solution. Defaults to None.
            expedite (bool, optional): If True, will not calculate expensive post-facto variables (e.g., photoionization heating, etc.) to save time. Defaults to False.

        Returns:
            None

        """
        if csv_file is None:
            csv_file = self.last_load
        self.windsoln = wind_solution(file=csv_file, calc_postfacto=True,expedite_postfacto=expedite)
        return
    

    def generate_rate_coeffs(self):
        """
        Generates rate coefficients for secondary ionization and populates an input array in inputs/rate_coeffs.inp.
        Rate coefficients are generated from interpolation over the Dere (2007) table.
        Should ALWAYS be run when changing spectrum (mostly done automatically when running Wind-AE's native spectrum functions).

        Returns:
            None

        """
        new_spec = np.atleast_2d(np.genfromtxt(self.wpath+'inputs/spectrum.inp',skip_header=9,delimiter=',')) #2D even for a one-node spectrum
        E_wl = new_spec[:,0]
        f = open(self.wpath+'inputs/spectrum.inp','r')
        ff = f.readlines()
        nspecies = int(ff[1].split(':')[1])
        species_new = [sp[:-2] for sp in ff[9].split(',')[2:][1::2]]
        species_new[-1] = species_new[-1][:-1]
        f.close()
        def Interpolater(j,m):
            species_ionized = species_new[m]
            species_name_spaced = McAtom.formatting_species_list([species_ionized])[0]
            ma = McAtom.atomic_species(species_name_spaced)
            Z = ma.Z
            Ne = ma.Ne
            species_ionizing = species_new[j]
            species_name_spaced = McAtom.formatting_species_list([species_ionizing])[0]
            ma = McAtom.atomic_species(species_name_spaced)
            ion_pot_m = ma.ion_pot

            Ion = Z-Ne+1
            dere = self.df[(self.df['Z']==Z)&(self.df['Ion']==Ion)].values[0][5:]
            dere = dere[np.isnan(dere)==False]
            split = len(dere)//2

            x = dere[:split]
            rho = dere[split:]
            I = self.df[(self.df['Z']==Z)&(self.df['Ion']==Ion)]['I'].values[0]
            k = 8.67e-5  # eV/K
            f = 2
            T = (I/k)*(np.exp(np.log(f)/(1-x))-f)
            E = k*T
            t = (k*T)/I
            R = t**(-1/2)*I**(-3/2)*rho*exp1(1/t)
            # spline = interp.CubicSpline(E[(E>40)&(E<ulim)]*const.eV,R[(E>40)&(E<ulim)])
            spline = CubicSpline(E*const.eV,R)

            E0 = E_wl - ion_pot_m #energy left after ionizing species m
            return spline(E0)

        # Write rate coefficients to inputs/rate_coeffs.inp (read at runtime by
        # load_rate_coeffs() in glq_rates.c) instead of src/rate_coeffs.h.
        # Format: comment header then nspecies^2 rows of npts comma-separated
        # floats; row index j*nspecies+m is the rate for a photoelectron
        # released from species j to secondarily ionize species m.
        # (The old rate_coeffs.h declared nspecies^2+nspecies rows but only
        # filled nspecies^2; the extra were zero-padding, never accessed.)
        nspecies = len(species_new)
        f = open(self.wpath+'inputs/rate_coeffs.inp', 'w')
        f.write('# Rate coefficients (cm^3/s) from Dere (2007)\n')
        f.write('# Row j*nspecies+m: photoelectron from species j ionizes species m\n')
        f.write('# NSPECIES: %d, NPTS: %d, NROWS: %d\n' % (nspecies, len(E_wl), nspecies**2))
        for j in range(nspecies):
            for m in range(nspecies):
                Rs = Interpolater(j, m)
                f.write(','.join('%.4e' % rs for rs in Rs) + '\n')
        f.close()
        return
    
    def load_planet(self, csv_file, calc_postfacto=True, expedite_postfacto=False, name='Loaded Planet',
                    print_atmo=True, print_warnings=True):
        """
        Loads a planet solution file into inputs/guess.inp as a new guess and updates input parameter folders.
        Ramping to a new planet with ramp_to() will rewrite parameter folders for the desired new planet, but the guess will remain the same.

        Args:
            csv_file (str): Path to the csv file containing the planet solution.
            calc_postfacto (bool, optional): If True, calculates post-facto variables (e.g., photoionization heating, etc.). Defaults to True.
            name (str, optional): Name of the planet, used for identification. Defaults to 'Loaded Planet'.
            print_atmo (bool, optional): If True, prints the atmosphere composition and mass fractions. Defaults to True.
            print_warnings (bool, optional): If True, prints warnings from the wind_solution analysis. Defaults to True.

        Returns:
            None
        """
        # load header and data
#         self.failed_deeper_bcs_ramp = False
        planet = wind_solution(file=csv_file, 
                               calc_postfacto=calc_postfacto,print_warnings=print_warnings, expedite_postfacto=expedite_postfacto)
        for j in range(planet.nspecies): #had a problem with adding spaces to e.g., 'He I'
            planet.species_list[j] = (planet.species_list[j]).replace(' ','')
            
        # All solver params (NSPECIES, M, ITMAX, RHOSCALE) are runtime — no defs.h needed.
        new_length   = len(planet.soln['q'][planet.soln['q']<=1])
        new_RHOSCALE = 10**np.floor(np.log10(planet.rho_rmin*0.1))
        if planet.conduction == 1:
            print("Conductive cooling is on. Setting max relaxation iterations to 1e3 to allow for stiff convergence.")
            print("  Expect long runtimes (minutes) when excecuting run_wind().\n",
                  "  It is not advisable to ramp to new solutions while conduction is on.")
            new_ITMAX = int(1e3)
        else:
            new_ITMAX = 100

                # write input parameters
        self.inputs.write_planet_params(*planet.planet_tuple)
        self.inputs.write_physics_params(*planet.physics_tuple)
        self.inputs.write_bcs(*planet.bcs_tuple)
        self.inputs.write_tech(*planet.tech_tuple)
        self.inputs.write_solver_params(new_length, new_ITMAX, new_RHOSCALE)
        #should load with solution in guess
        self.inputs.write_flags(*planet.flags_tuple,integrate_out=planet.flags_tuple[0])
        self.inputs.write_additional_params(*planet.add_tuple)
        self.inputs.write_spectrum(*planet.spectrum_tuple)
        self._staged_inputs = {} # input files now match the loaded solution
        self.generate_rate_coeffs()
        # load planet as guess.inp if not already
        if csv_file != 'inputs/guess.inp':
            sub = Popen(["cp", csv_file, self.wpath+'inputs/guess.inp'],
                        stdout=PIPE, stderr=PIPE,bufsize=1, universal_newlines=True)
            sub.wait()
            output, error_output = sub.communicate()
            if error_output:
                self._normal_print(f'ERROR: Failed loading {csv_file:s} as guess.inp\n')
                print(error_output)
                return
        # If all is successful update wind_simulation object
        sub = Popen(["cp", 'inputs/guess.inp', 'saves/windsoln.csv'],cwd=self.workdir, stdout=PIPE, stderr=PIPE)
        sub.wait()
        output, error_output = sub.communicate()
        if error_output:
            self._normal_print(f'ERROR: Failed copying {csv_file:s} into saves/windsoln.csv\n')
            print(error_output)
            return
        
        self.guess = planet
        self.windsoln = planet
        self.system = system(*planet.planet_tuple, name=name)
        self.mu = planet.calc_mu()[0]
        # self.atmosphere = atmosphere(self.system,
        #                              self.guess.T_rmin*self.guess.scales[3],
        #                              self.mu,
        #                              kappa_opt=self.strat_kappa)
        # self.atmosphere.windbase_radius(self.guess.rho_rmin
        #                                 *self.guess.scales[1])
        self.physics = physics(*planet.physics_tuple)
        if print_atmo==True:
            print("Atmosphere Composition")
            print('  Species:   '+(',        '.join('%s' %sp.replace(' ','') for sp in planet.species_list)))
            print('  Mass frac: '+(', '.join('%.2e' %hx for hx in planet.HX)))
            print('')
        
        self.ramp_class = "system"
        self.last_load = csv_file
        return


    def load_spectrum(self, generate=False, wl_norm=1e-7, print_warnings=False):
        """ 
        Loads a high resolution spectrum and, if generate=True, smooths it, keeping the flux at ionization edges for the species in the current windsoln accurate, and conserving flux locally in the vicinity of spectral peaks. The spectrum specified in the windsoln is the one loaded and smoothed.
        One can change the spectrum using ramp_to_user_spectrum() to ramp to a user-input spectrum or change the wavelength range and integrated flux via ramp_spectrum(). To change the total flux but maintain spectrum shape and range, use ramp_Ftot().

        Note: internal wind_ae code (ramp_spectrum(), ramp_to_user_spectrum()) no longer calls this function itself; it builds any glq_spectrum objects it needs directly. This function remains available for interactively inspecting/plotting the high resolution source spectrum behind the current windsoln.

        Args:
            generate (bool, optional): If True, generates a new smoothed spectrum stored in inputs/spectrum.inp. Defaults to False.
            wl_norm (float, optional): Converts nm to cm. Should not need to be changed. Defaults to 1e-7.
            print_warnings (bool, optional): If True, prints warnings from McAstro/planets/insolation/glq_spectrum.csv. Defaults to False.

        Returns:
            None
        """
        if self.windsoln.spec_src_file != 'scaled-solar':
            self.spectrum = spectrum(lisird=False,spectrum_file=self.windsoln.spec_src_file,
                                     wl_norm=wl_norm,print_warning=print_warnings)
        else:
            self.spectrum = spectrum(date=self.windsoln.spec_date, wl_norm=wl_norm,
                                     print_warning=print_warnings)
        for name in self.windsoln.species_list:
            self.spectrum.add_species(name)
        for j in range(self.windsoln.nspecies):
            self.windsoln.species_list[j] = (self.windsoln.species_list[j]).replace(' ','')
        # A monofrequency windsoln has spec_resolved/spec_normalized/spec_window
        # equal to a single (degenerate, lob==upb) wavelength. The glq_spectrum
        # smoothing/binning pipeline underneath set_resolved()/set_normalized()/
        # set_window() (truncate_spectrum -> normalize -> smooth_spectrum ->
        # set_abscissas) requires a non-degenerate window and errors out (or
        # silently produces an empty/NaN result) if given one, so it is skipped
        # for mono windsolns. self.spectrum is left spanning the full native
        # high-resolution source range instead, which is what it's used for
        # in practice (plotting/bounds-checking against the source spectrum).
        if self.windsoln.spec_kind.lower() == 'mono':
            if print_warnings:
                self._normal_print(
                    "WARNING: load_spectrum() called on a monofrequency windsoln.\n"
                    "         The McAstro glq_spectrum smoothing pipeline cannot\n"
                    "         re-derive a degenerate (single-wavelength) window,\n"
                    "         so self.spectrum reflects the full native source\n"
                    "         spectrum rather than the windsoln's current window.\n"
                    "         To (re)generate a monofrequency inputs/spectrum.inp,\n"
                    "         use ramp_spectrum(goal_spec_range=[wl]) instead.")
            if generate:
                self._normal_print(
                    "ERROR: load_spectrum(generate=True) is not supported for a\n"
                    "       monofrequency windsoln (glq_spectrum cannot write a\n"
                    "       degenerate window). Use ramp_spectrum(goal_spec_range=[wl])\n"
                    "       to (re)generate a monofrequency inputs/spectrum.inp.")
            return
        soln_resolved = self.windsoln.spec_resolved/wl_norm
        self.spectrum.set_resolved(*soln_resolved)
        soln_normalized = self.windsoln.spec_normalized/wl_norm
        self.spectrum.set_normalized(*soln_normalized)
        soln_window = self.windsoln.spec_window/wl_norm
        self.spectrum.set_window(*soln_window, kind=self.windsoln.spec_kind)
        if generate:
            self.spectrum.generate(kind=self.windsoln.spec_kind, savefile=self.wpath+'inputs/spectrum.inp')
            self.generate_rate_coeffs()
        return

    
    def save_planet(self, filename=None, filepath='', overwrite=False, polish=False):
        """
        Copies wind_ae/saves/windsoln.csv to the desired folder.
        Note: It is not necessary to define a folder. All files will be saved in the saves/ repo by default.

        Args:
            filename (str, optional): Name and/or path+name. .csv not required. Defaults to None.
            filepath (str, optional): Path to the folder where the file will be saved. Defaults to ''.
            overwrite (bool, optional): If True, will overwrite existing file with the same name. Defaults to False.
            polish (bool, optional): If True, will polish the boundary conditions before saving. Defaults to False.

        Returns:
            None
        """
        if polish == True:
            self.polish_bcs()
        folder = filepath
        name = filename
        if folder != '':
            if len(folder) > 1 and folder[-1] != '/':
                folder += '/'
            os.makedirs(folder, exist_ok=True)
        if name is not None:
            if name[-4:] != '.csv':
                name = folder+name+'.csv'
            else:
                name = folder+name
        else:
            Mp, Rp, Mstar, semimajor, Ftot, Lstar = self.windsoln.planet_tuple
            name = (self.wpath+("saves/Mp:{:g}_Rp:{:g}_Mstar:{:g}_a:{:g}_Ftot:{:g}_Nsp:{:d}_Spect:{:s}.csv"
                             .format(Mp, Rp, Mstar, semimajor, Ftot, 
                                     self.windsoln.nspecies, self.windsoln.spectrum_tuple[3])))
        if not overwrite and os.path.isfile(name):
            self._normal_print('File already exists.\n'
                  '  To overwrite use save_planet(overwrite=True).')
            return
        print("Saving %s" % name)
        sub = Popen(["cp", self.wpath+'saves/windsoln.csv', name],
                    stdout=PIPE, stderr=PIPE)
        sub.wait()
        output, error_output = sub.communicate()
        if error_output:
            print(error_output)
        return
    
    
    
    def easy_output_file(self, outputs=['v', 'T', 'rho'],
                         output_file='output.dat',
                         comments='', overwrite=False):
        """
        Writes desired solution variables to a csv file that can be easily shared.

        Args:
            outputs (list of str, optional): Desired solution columns. 'r' not required. Defaults to ['v', 'T', 'rho'].
            output_file (str, optional): Output file name. Can include path. Defaults to 'output.dat'.
            comments (str, optional): Additional comments to include in the header. Defaults to ''.
            overwrite (bool, optional): If True, will overwrite existing file. Defaults to False.

        Returns:
            None
        """
        if not overwrite and os.path.isfile(output_file):
            self._normal_print('File already exists.\n'
                  '  To overwrite use set overwrite=True.')
            return
        f = open(output_file,'w')
        self.windsoln.add_user_vars()
        s = self.windsoln
    #     if len(comments) == 0:
        header = f'#Planet: {s.Mp/const.Mjupiter:.4f} Mjup, {s.Rp/const.Rjupiter:.4f} Rjup, {s.semimajor/const.au:.3f} au \n'
        header += f'#Star: {s.Mstar/const.Msun:.3f} Msun, {s.Lstar/const.Lsun:.3f} Lsun \n'
        header += f'#Spectrum: {s.Ftot:.0f} ergs/s/cm2, {s.spectrum_tuple[3]}, [{s.spec_normalized[0]:.3f},{s.spec_normalized[1]:.3f}] nm\n'
        comments = header + '#'+comments+'\n'    
        f.write(comments)
        col_line='r,r/Rp'
        for var in outputs:
            if var != 'r':
                col_line += f',{var}'
        col_line+='\n'
        f.write(col_line)

        for i in range(len(s.soln['r'])):
            line = '%.1f,%.3f' %(s.soln['r'][i],s.soln_norm['r'][i])    
            for var in outputs:
                if var != 'r':
                    line += ',%.5e' %s.soln[var][i]
            line+='\n'
            f.write(line)
        f.close() 
        
        return



    # ------------------------------------------------------------------
    # Setting individual input parameters by name
    # ------------------------------------------------------------------
    # name: (tuple attribute in windsoln, index, inputs.write_* function, units)
    # units: None = value is passed to the input file unchanged;
    #        'rho', 'T' = cgs value divided by windsoln.scales_dict[units];
    #        'Ncol' = cgs value divided by the per-species Ncol scale.
    _INPUT_MAP = {
        # planet_params.inp
        'Mp':                ('planet_tuple',  0, 'write_planet_params', None),   # g
        'Rp':                ('planet_tuple',  1, 'write_planet_params', None),   # cm
        'Mstar':             ('planet_tuple',  2, 'write_planet_params', None),   # g
        'semimajor':         ('planet_tuple',  3, 'write_planet_params', None),   # cm
        'Ftot':              ('planet_tuple',  4, 'write_planet_params', None),   # erg/cm2/s
        'Lstar':             ('planet_tuple',  5, 'write_planet_params', None),   # erg/s
        # phys_params.inp
        'HX':                ('physics_tuple', 0, 'write_physics_params', None),  # mass fractions
        'molec_adjust':      ('physics_tuple', 2, 'write_physics_params', None),
        'kappa_opt':         ('physics_tuple', 4, 'write_physics_params', None),  # cm2/g
        'kappa_IR':          ('physics_tuple', 5, 'write_physics_params', None),  # cm2/g
        'gamma':             ('physics_tuple', 6, 'write_physics_params', None),
        # bcs.inp
        'Rmin':              ('bcs_tuple',     0, 'write_bcs', None),             # Rp
        'Rmax':              ('bcs_tuple',     1, 'write_bcs', None),             # Rp
        'rho_rmin':          ('bcs_tuple',     2, 'write_bcs', 'rho'),            # g/cm3
        'T_rmin':            ('bcs_tuple',     3, 'write_bcs', 'T'),              # K
        'Ys_rmin':           ('bcs_tuple',     4, 'write_bcs', None),             # neutral fraction
        'Ncol_sp':           ('bcs_tuple',     5, 'write_bcs', 'Ncol'),           # cm-2
        'erf_drop':          ('bcs_tuple',     6, 'write_bcs', None),             # normalized (V0)
        # tech.inp
        'breezeparam':       ('tech_tuple',    0, 'write_tech', None),
        'rapidity':          ('tech_tuple',    1, 'write_tech', None),
        'erfn':              ('tech_tuple',    2, 'write_tech', None),
        'mach_limit':        ('tech_tuple',    3, 'write_tech', None),
        # flags.inp
        'integrate_outward': ('flags_tuple',   0, 'write_flags', None),
        'tidalforce':        ('flags_tuple',   1, 'write_flags', None),
        'linecool':          ('flags_tuple',   2, 'write_flags', None),
        'bolo_heat_cool':    ('flags_tuple',   3, 'write_flags', None),
        'conduction':        ('flags_tuple',   4, 'write_flags', None),
        'recombo_cool':      ('flags_tuple',   5, 'write_flags', None),
        'free_free_cool':    ('flags_tuple',   6, 'write_flags', None),
        'molec_layer':       ('flags_tuple',   7, 'write_flags', None),
    }
    # Inputs that cannot be set by name, and what to use instead
    _INPUT_REDIRECTS = {
        'species_list':  "add_metals() or remove_metals()",
        'atomic_masses': "add_metals() or remove_metals() (masses follow the species)",
        'spectrum':      "ramp_spectrum() or ramp_to_user_spectrum() (rate coefficients must be regenerated)",
    }
    _PER_SPECIES_INPUTS = ('HX', 'Ys_rmin', 'Ncol_sp')

    def _input_scales(self, name):
        '''Returns the factor(s) that convert the cgs value of input `name` to the
        value written in the input file (cgs = file value * factor).'''
        units = self._INPUT_MAP[name][3]
        if units is None:
            return 1.0
        if units == 'Ncol':
            return np.array([self.windsoln.scales_dict['Ncol_'+sp.replace(' ','')]
                             for sp in self.windsoln.species_list])
        return self.windsoln.scales_dict[units]

    def _species_index(self, species):
        '''Index of `species` in windsoln.species_list. Accepts any format McAstro
        understands, e.g. 'HeI', 'He I', 'he1'.'''
        unspaced = [sp.replace(' ','') for sp in self.windsoln.species_list]
        key = str(species).replace(' ','')
        if key not in unspaced:
            try:
                key = McAtom.formatting_species_list([species])[0].replace(' ','')
            except Exception:
                pass
        if key not in unspaced:
            raise KeyError(f"Species '{species}' is not in the current solution. "
                           f"Species present: {unspaced}")
        return unspaced.index(key)

    def get_input(self, name=None, normalized=False):
        '''
        Returns the current value of an input parameter by name, in the same units
        set_inputs() takes. Values staged with set_inputs() but not yet run are returned
        in place of the loaded solution's values, since those are what the input files hold.

        Args:
            name (str or None): Name of the input parameter (e.g., 'Rmax', 'T_rmin', 'Ncol_sp').
                                If None, returns a dict of all settable inputs.
            normalized (bool): If True, returns the value as written in the input file
                               (rho_rmin in units of 1e-15 g/cm3, T_rmin in 1e4 K, Ncol_sp in 1e17 cm-2).
                               Defaults to False (cgs; radii in Rp).

        Returns:
            float, np.ndarray or dict: Value(s) of the input parameter(s). Per-species
                                       inputs (HX, Ys_rmin, Ncol_sp) are arrays in the order of
                                       sim.windsoln.species_list.
        '''
        if name is None:
            return {n: self.get_input(n, normalized=normalized) for n in self._INPUT_MAP}
        if name in self._INPUT_REDIRECTS:
            raise KeyError(f"'{name}' is not a scalar input. Use {self._INPUT_REDIRECTS[name]}.")
        if name not in self._INPUT_MAP:
            raise KeyError(f"Unknown input '{name}'. Options: {', '.join(self._INPUT_MAP)}")
        tup, idx, writer, units = self._INPUT_MAP[name]
        vals = self._staged_inputs.get(tup, getattr(self.windsoln, tup))
        val = vals[idx]
        if name in self._PER_SPECIES_INPUTS or name == 'erf_drop':
            val = np.array(val, dtype=float)
        if not normalized:
            val = val * self._input_scales(name)
        return val

    def set_inputs(self, run=False, normalized=False, **values):
        '''
        Sets one or more input parameters by name and rewrites the corresponding input files.
        Replaces the pattern of copying a tuple, editing an index, and calling sim.inputs.write_*().

        Example:
            sim.set_inputs(Rmax=10, T_rmin=1500)              # stage new values in the input files
            sim.run_wind()
            sim.set_inputs(Ncol_sp={'HeI': 1e15}, run=True)    # change one species, then run

        Values are cgs, except Rmin and Rmax (units of Rp), Ys_rmin (neutral fraction),
        HX (mass fractions) and erf_drop (normalized velocity; see sim._erf_velocity()).
        rho_rmin, T_rmin and Ncol_sp are converted to the code's normalized units for you.
        Call sim.get_input() to see all settable names and their current values.

        Per-species inputs (HX, Ys_rmin, Ncol_sp) take either a full array in the order of
        sim.windsoln.species_list, or a dict of only the species to change, e.g. {'HeI': 0.9}.

        Notes:
            - Values are only applied to the solution on the next run_wind(). If that run fails,
              sim.windsoln still holds the old values, but the input files keep the new ones.
            - Several calls before a run accumulate: set_inputs(Rmax=10); set_inputs(T_rmin=1500)
              keeps both. Staged values are cleared by run_wind() and load_planet().
            - Large jumps (e.g., in Mp, Ftot, or Rmin) are unlikely to converge from the current
              guess. Use the ramping functions (ramp_to, ramp_var, ramp_Rmin, etc.) for those.
            - The spectrum and species list cannot be set here; use ramp_spectrum() and
              add_metals()/remove_metals(), which also regenerate the rate coefficients.

        Args:
            run (bool): If True, calls run_wind() after writing the input files. Defaults to False.
            normalized (bool): If True, values are taken as already in the code's normalized units
                               (as in sim.windsoln.bcs_tuple) and are not converted. Defaults to False.
            **values: name=value pairs, e.g. Rmax=10, linecool=0.

        Returns:
            int or None: run_wind() status code if run=True, else None.
        '''
        if not hasattr(self, 'windsoln'):
            raise RuntimeError("No solution loaded. Call sim.load_planet() first.")
        new_tuples = {}
        for name, val in values.items():
            if name in self._INPUT_REDIRECTS:
                raise KeyError(f"'{name}' cannot be set with set_inputs(). Use {self._INPUT_REDIRECTS[name]}.")
            if name not in self._INPUT_MAP:
                raise KeyError(f"Unknown input '{name}'. Options: {', '.join(self._INPUT_MAP)}")
            tup, idx, writer, units = self._INPUT_MAP[name]
            if tup not in new_tuples:
                current = self._staged_inputs.get(tup, getattr(self.windsoln, tup))
                new_tuples[tup] = list(current)
            scale = 1.0 if normalized else self._input_scales(name)

            if name in self._PER_SPECIES_INPUTS:
                arr = np.array(new_tuples[tup][idx], dtype=float).copy()
                nspecies = len(self.windsoln.species_list)
                if isinstance(val, dict):
                    for sp, v in val.items():
                        j = self._species_index(sp)
                        arr[j] = v / (scale[j] if np.ndim(scale) else scale)
                else:
                    val = np.atleast_1d(np.asarray(val, dtype=float))
                    if len(val) != nspecies:
                        raise ValueError(f"{name} needs {nspecies} values (one per species in "
                                         f"{self.windsoln.species_list}), got {len(val)}. "
                                         "Pass a dict, e.g. {'HeI': value}, to change only some species.")
                    arr = val / scale
                new_tuples[tup][idx] = arr
            elif name == 'erf_drop':
                val = np.asarray(val, dtype=float)
                if val.shape != (2,):
                    raise ValueError("erf_drop needs 2 values.")
                new_tuples[tup][idx] = val
            else:
                if np.ndim(val) != 0:
                    raise ValueError(f"{name} takes a single value, got {val}.")
                new_tuples[tup][idx] = float(val) / scale

        if 'physics_tuple' in new_tuples and 'HX' in values:
            total = np.sum(new_tuples['physics_tuple'][0])
            if abs(total - 1) > 1e-6:
                print(f"WARNING: Mass fractions (HX) sum to {total:.6f}, not 1.")

        writers = {tup: writer for tup, _, writer, _ in self._INPUT_MAP.values()}
        for tup, vals in new_tuples.items():
            writer = getattr(self.inputs, writers[tup])
            if tup == 'flags_tuple':
                writer(*vals, integrate_out=bool(vals[0]))
            else:
                writer(*vals)
            self._staged_inputs[tup] = vals

        if run:
            return self.run_wind()
        return None

    def run_wind(self, expedite=False, calc_postfacto=True, verbose=False, retry=False):
        """
        Runs the C relaxation code. If successful, returns 0, saves solution in saves/windsoln.csv, and copies this solution to be the next guess in inputs/guess.inp.

        Args:
            expedite (bool, optional): If True, will also run outward integration. Will return 4 if relaxation code has solved, but outward integration fails (does not affect profile or mass loss accuracy). Defaults to False.
            calc_postfacto (bool, optional): If True, performs post-facto calculations (e.g., heating/cooling, number density, etc.). Defaults to True.
            verbose (bool, optional): If True, prints the full C code output. Useful for debugging (note: will not report segfaults). Defaults to False.
            retry (bool, optional): If True, retries on analysis errors. Defaults to False.

        Returns:
            int: Status code.
                0 - Both relaxation and outward integration have succeeded (if expedite=False), or relaxation has succeeded (if expedite=True).
                4 - Relaxation has succeeded, but outward integration has failed.
                1 - Relaxation has failed.
                2 - Error in copying saves/windsoln.csv to inputs/guess.inp (rare).
                3 - Analysis error when executing wind_solution() to load current solution into windsoln object.
        """
        # Values staged with set_inputs() are now in the input files and are used by this run;
        # afterwards windsoln (success) or the caller's own writes are the reference again.
        staged_flags = self._staged_inputs.get('flags_tuple')
        self._staged_inputs = {}
        # Run wind relaxation code
        if expedite == True: #do not integrate out, else use default of loaded solution
            flags = staged_flags if staged_flags is not None else self.windsoln.flags_tuple
            self.inputs.write_flags(*flags,integrate_out=False)
        sub = Popen(self.path+'bin/relaxed_ae',cwd=self.workdir, stdout=PIPE, stderr=PIPE,bufsize=1, universal_newlines=True) 
        output, error_output = sub.communicate()
        if error_output or sub.returncode != 0:
            if verbose is True:
                print(output)
                print(error_output)
            if ('bsstep' in error_output) or ('odeint' in error_output):
                # odeint/bsstep are only called by integrate_ode() (src/intode.c), i.e., ONLY the outward
                # integration past the sonic point. Relaxation (solvde) and all other failures return 1 below.
                # The C code saves the converged relaxation solution before integrating outward (src/main.c).
                self.load_planet(self.wpath+'saves/windsoln.csv',calc_postfacto=calc_postfacto,
                                 print_atmo=False,print_warnings=False)
                # keep outward integration on so callers can retry (e.g., after raising Ncol_sp)
                self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=True)
                return 4
            else:
                return 1

        else:
            # If successful then update our guess to new solution
            sub = Popen(["cp", 'saves/windsoln.csv', 'inputs/guess.inp'],cwd=self.workdir,
                        stdout=PIPE, stderr=PIPE,bufsize=1, universal_newlines=True)
            output, error_output = sub.communicate()
            if error_output:
                print(error_output)
                return 2
            #if calc_postfacto==True, takes time to run add_user_vars()
            self.windsoln = wind_solution(file=self.wpath+'saves/windsoln.csv', calc_postfacto=calc_postfacto, print_warnings=False)
            if self.windsoln.error:
                # If we ran into analysis errors and not runtime errors, then
                # we probaby need to converge the bcs.
                if not retry:
                    # Check retry to avoid infinite recursion
                    self._normal_print("Retry triggered")
                    self.converge_mol_atomic_transition(_called_in_ramp_bcs=True)
                    self.converge_Ncol_sp(expedite=False)
                    self.converge_Ys_rmin(quiet=True)
                    return self.run_wind(retry=True)
                else:
                    self._normal_print("Failed on retry to fix analysis errors")
                    return 3
            # saves/windsoln.csv and inputs/guess.inp are the same
            self.guess = self.windsoln
            return 0
                     

# Ramping Functions

    def direct_solve(self, system, expedite=False, calc_postfacto=True, verbose=False):
        """
        Writes input files directly from a system object and runs the relaxation code without any intermediate ramping steps.  Useful when the loaded guess is already close to the target system (e.g. re-solving after a small parameter change, or when providing a hand-crafted initial guess). Rarely works due to sensitivity of relaxation method.

        All physics, boundary conditions, flags, technical parameters, spectrum, and additional parameters are taken from the current self.windsoln; only the six planetary system parameters (Mp, Rp, Mstar, semimajor, Ftot, Lstar) are overwritten from the supplied system object.

        Args:
            system (system): Target planetary system in cgs units.Must be a system object with attributes Mp, Rp, Mstar, semimajor, Ftot, and Lstar.
            expedite (bool, optional): Passed directly to run_wind().  If True, skips outward integration and returns immediately after the relaxation solve.  Defaults to False.
            calc_postfacto (bool, optional): Passed directly to run_wind().  If True, runs add_user_vars() after a successful solve.  Defaults to True.
            verbose (bool, optional): Passed directly to run_wind().  If True, prints the C binary's stdout/stderr.  Defaults to False.

        Returns:
            int: Status code from run_wind().
                0  - Relaxation (and outward integration if expedite=False) succeeded.
                1  - Relaxation failed.
                2  - Failed to copy saves/windsoln.csv to inputs/guess.inp.
                3  - Analysis error when loading wind_solution after a successful solve.
                4  - Relaxation succeeded but outward integration failed. Solution is still saved and valid.
        """
        # Build a planet_tuple from the target system, preserving the stored Lstar
        # if the system object carries it (all six fields of planet_tuple).
        target_planet_tuple = (system.Mp,system.Rp,system.Mstar,system.semimajor,system.Ftot,system.Lstar,)

        # Write planet parameters from the target system
        self.inputs.write_planet_params(*target_planet_tuple)

        # All other inputs come verbatim from the currently loaded solution so that
        # physics, flags, BCs, spectrum, etc. are consistent with the existing guess.
        self.inputs.write_physics_params(*self.windsoln.physics_tuple)
        self.inputs.write_bcs(*self.windsoln.bcs_tuple)
        self.inputs.write_tech(*self.windsoln.tech_tuple)
        _m   = len(self.windsoln.soln['q'][self.windsoln.soln['q']<=1])
        _it  = int(1e3) if self.windsoln.conduction else 100
        _rho = 10**np.floor(np.log10(self.windsoln.rho_rmin*0.1))
        self.inputs.write_solver_params(_m, _it, _rho)
        self.inputs.write_flags(*self.windsoln.flags_tuple,
                                integrate_out=self.windsoln.flags_tuple[0])
        self.inputs.write_additional_params(*self.windsoln.add_tuple)
        self.inputs.write_spectrum(*self.windsoln.spectrum_tuple)
        # write_spectrum() rewrites inputs/spectrum.inp (even though the spectral
        # data itself is unchanged, verbatim from self.windsoln): regenerate
        # rate_coeffs.inp so it's guaranteed present/in sync in this workdir
        # (e.g. if direct_solve() is ever the first spectrum-writing call made
        # against a fresh workdir).
        self.generate_rate_coeffs()

        return self.run_wind(expedite,calc_postfacto,verbose)
    
    def ramp_to(self, system=None, intermediate_converge_bcs=False, final_polish=False,
                integrate_out=True, static_bcs=False, make_plot=False,verbose=False):
        """
        Ramps the current wind solution to a new system. Wrapper for ramp_Ftot(), ramp_grav(), ramp_star().

        Args:
            system (system, optional): The target system to ramp towards. Syntax: system = system(Mp, Rp, Mstar, a, Ftot, Lstar) in cgs. Defaults to None.
            intermediate_converge_bcs (bool, optional): If True, converges boundary conditions during and after each ramp function. Increases runtime, but may improve likelihood of convergence for sensitive solutions or solutions distant from the initial guess. Defaults to False.
            final_polish (bool, optional): If True, converges boundary conditions (i.e. polish_bcs()) after all ramping is done. Defaults to False.
            integrate_out (bool, optional): If True, integrates final solution out past sonic point to Coriolis radius. Defaults to True.
            static_bcs (bool, optional): If True, keeps current boundary conditions static during ramping. Defaults to False.
            make_plot (bool, optional): If True, generates velocity, temperature, density, and ionization fraction plots of steps in the ramping process. Defaults to False.

        Returns:
            int: Status code. 0 for success, other values for failure modes.
        """
        if (system is None):# and physics is None):
            self._normal_print("Please provide a system to ramp towards. system=system(Mp,Rp,Mstar,a,Ftot,Lstar).")
            return 0
        if static_bcs is None:
            static_bcs = self.static_bcs
        else:
            self.static_bcs = static_bcs #holds bcs to static for rest of runs

        fail = 0
        result = 0
        if system is not None:
            self.ramp_class = "system"
            target_planet_tuple = np.array([system.Mp,system.Rp,system.Mstar,system.semimajor,system.Ftot,system.Lstar])
            individual_ramp = True
            if np.sum(np.abs((target_planet_tuple - np.array(self.windsoln.planet_tuple))/target_planet_tuple)) < 0.1:
                if self.direct_solve(system) == 0:
                    individual_ramp = False
                    self._normal_print("Direct solve successful. No ramping needed. Proceeding...")

            if individual_ramp:
                result = self.ramp_var("Ftot", system.value("Ftot"),
                                    converge_bcs=intermediate_converge_bcs, make_plot=make_plot,
                                    expedite=True,static_bcs=static_bcs,
                                    integrate_out=False,verbose=verbose)
                fail = result
                
                if (fail != 0) and (fail != 5):
                    return fail  
                
                # Ramps Mp and Rp simultaneously, ~constant surface gravity
                result = self.ramp_grav(system, converge_bcs=intermediate_converge_bcs,
                                    make_plot=make_plot, expedite=True,static_bcs=static_bcs,
                                    integrate_out=False,verbose=verbose)
                if result != 0: #keep an earlier polish failure (5) unless this step failed
                    fail = result

                if (fail != 0) and (fail != 5):
                    return fail

                # Ramps Mstar and semimajor simultaneously, ~constant Hill radius
                result = self.ramp_star(system, converge_bcs=intermediate_converge_bcs,
                                    make_plot=make_plot, expedite=True,static_bcs=static_bcs,
                                    integrate_out=False,verbose=verbose)
                if result != 0:
                    fail = result

        if final_polish == True:
            polish = self.polish_bcs(integrate_out,static_bcs)
            if fail in (0, 5): #final polish status supersedes intermediate polish status
                fail = polish
        elif (integrate_out == True) & (final_polish == False):
            rmax = self.converge_Rmax()
            if (fail == 0) and (rmax != 0):
                fail = rmax

        return fail

    
    def ramp_Ftot(self, F_goal, converge_bcs=False, expedite=False, integrate_out=True,
                  static_bcs=False, make_plot=True):
        """
        Ramps the current wind solution to a new Ftot in ergs/s/cm2.

        Args:
            F_goal (float): The target Ftot value to ramp towards.
            converge_bcs (bool, optional): If True, converges boundary conditions after ramping Ftot. Defaults to False.
            expedite (bool, optional): If True, expedites the ramping process, but may reduce likelihood of convergence for sensitive solutions. Defaults to False.
            integrate_out (bool, optional): If True, integrates out past the sonic point. Defaults to True.
            static_bcs (bool, optional): If True, uses static boundary conditions. Defaults to False.
            make_plot (bool, optional): If True, produces a four panel plot of velocity, temperature, density, and ionization fraction for steps in the ramping process. Defaults to True.

        Returns:
            int: Status code from ramp_var.
        """
        if static_bcs is None:
            static_bcs = self.static_bcs
        else:
            self.static_bcs = static_bcs
        return self.ramp_var("Ftot",F_goal,converge_bcs=converge_bcs,make_plot=make_plot,
                        expedite=expedite,integrate_out=integrate_out,static_bcs=static_bcs)
    
    
    def ramp_var(self, var, var_end, var_class=None, delta=0.02,
                 delta_additive=False, converge_bcs=False, make_plot=True,
                 expedite=False, integrate_out=True, static_bcs=False,verbose=False):
        """
        Ramps a variable in the system or physics class to a target value with adaptive stepsizes.

        Args:
            var (str): Name of the variable to ramp. Options:
                var_class='system': var = 'Ftot', 'Mp', 'Rp', 'Mstar', 'semimajor'
                var_class='physics': var = 'HX', 'species_list', 'atomic_masses', 'Z', 'ne', 'molec_adjust'
            var_end (float): Target value for the variable.
            var_class (str, optional): Class of the variable ('system' or 'physics'). Defaults to None.
            delta (float, optional): Default stepsize. Defaults to 0.02.
            delta_additive (bool, optional): If True, uses additive steps. Defaults to False.
            converge_bcs (bool, optional): If True, converges boundary conditions during ramping. Defaults to False.
            make_plot (bool, optional): If True, plots ramping progress. Defaults to True.
            expedite (bool, optional): If True, expedites ramping. Defaults to False.
            integrate_out (bool, optional): If True, integrates out after ramping. Defaults to True.
            static_bcs (bool, optional): If True, uses static boundary conditions. Defaults to False.

        Returns:
            int: Status code. 0 for success, other values for failure modes.
        """
        if var_class is None:
            var_class = self.ramp_class
        if var_class == "system":
            var_val = self.system.value(var)
        elif var_class == "physics":
            var_val = self.physics.value(var)
        else:
            self._normal_print("Unrecognized variable class for ramping: %s"
                  .format(var_class))
            return -100
        
        if (var == "Mp") or (var=='Mstar') or (var == "atomic_mass"):
            var_unit = 'g'
        elif (var == "Rp") or (var == "semimajor"):
            var_unit = 'cm'
        elif var == "Ftot":
            var_unit = 'ergs/s/cm2'
        elif var == "Lstar":
            var_unit = 'ergs/s'
        elif var == "molec_adjust":
            var_unit = '[m_H]'
        else:
            var_unit = ''
        print(f'\rRamping {str(var)} from {float(var_val):.3e} to {float(var_end):.3e} {str(var_unit)}.',
              end='                                                     \n')
        self.last_print_rastered = True
        if var_val == var_end or abs(var_val-var_end)/var_end < 1e-10:
            print(f'  {var:s} already done.',
                  end='                                                 \n')
            return 0
        if static_bcs is None:
            static_bcs = self.static_bcs
        else:
            self.static_bcs = static_bcs
        # Make sure inputfile matches the planet's parameters and hasn't changed
        self.inputs.write_planet_params(*self.windsoln.planet_tuple)
        self.inputs.write_physics_params(*self.windsoln.physics_tuple)
        if expedite==True:
            # Turn off integrating inward and outward
            expedite_flag_tuple = self.windsoln.flags_tuple
            original_flag_tuple = [x for x in expedite_flag_tuple]
            expedite_flag_tuple[3] = self.windsoln.bolo_heat_cool
            expedite_flag_tuple[0] = 0
            self.inputs.write_flags(*expedite_flag_tuple,integrate_out=False)
        # Check if ramping up or down
        flip = 1
        if var_val > var_end:
            flip *= -1
        delta *= flip
        if make_plot:
            # Setup plots for real time analysis of ramping
            fig, ax = plt.subplots(2, 2)
            # Plot current state before ramping
            max_sonic = self.windsoln.R_sp
            four_panel_plot(self.windsoln, ax,
                            label=(f'{var_val:.2e}'),
                            sub_sonic=True, past_rmin=True)
            fig.tight_layout()
            fig.canvas.draw()
            # Use percentage change to show change
            # Every n steps to prevent clutter
            plot_cntr = 0
            plot_every_pc = 0.10  # percent change between plots
            plot_every_n = 5  # successful steps between plots
        # Use deepcopy of current system to ramp to final system
        temp = None
        if var_class == "system":
            temp = self.system.deepcopy()
        elif var_class == "physics":
            temp = self.physics.deepcopy()
        failed = 0
        prcnt_chng = 1.0
        conv_cntr = 0
        conv_every_pc = 0.25
        conv_every_n = 10
        while (var_val != var_end):
            
            # Ramp temp system and write to planet parameters
            val_temp = var_val
            if delta_additive:
                val_temp += delta
            else:
                val_temp *= 1+delta
            if (flip*val_temp > flip*var_end):
                val_temp = var_end
            temp.assign(var, val_temp)
            if var_class == "system":
                self.inputs.write_planet_params(*temp.system_tuple())
            elif var_class == "physics":
                self.inputs.write_physics_params(*temp.physics_tuple())
            print("\r  Trying: {:s}:{:.6e}, delta:{:.4g}                   "
                  .format(var, val_temp, flip*(val_temp-var_val)/var_val),
                   end="                                                   ")
            self.last_print_rastered = True
            # See if can relax to partially ramped system
#             if converge_bcs:
#                 self.converge_mol_atomic_transition() #TEST - can afford to run each step
            result = self.run_wind(expedite=True,calc_postfacto=False)
            if result != 0:
                failed += 1
                delta /= 2.
                # Try converging. Can be expensive, so try only when smaller steps isn't working.
#                 if failed == 4:
#                     self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
#                                  10, #an arbitrary value that works well for ramping
#                                  self.windsoln.bcs_tuple[-1])
                if failed == 5:
#                     self.isotherm_start(run_wind=False) #updates where bolometric heat/cool dominate
                    if static_bcs:
                        # Converge boundary conditions on partial solution
                        self._raster_print("\n   ...Intermediate ramping BCs activated. Static_bcs=True, so will not ramp BCs (may affect ability to converge).")
                    else:
                        # self._raster_print("   ...Intermediate ramping BCs activated.\n")
                        self._raster_print("\n   ...Intermediate ramping BCs activated.")
                    self.ramp_base_bcs(static_bcs=static_bcs,tolerance=0.05)
                    self.converge_mol_atomic_transition()
                    self.converge_Ncol_sp(expedite=True,quiet=True)
                    self.converge_Ys_rmin(quiet=True)
            elif result == 2:
                self._normal_print("\nFailed to copy. Not good.")
                return 2
            else:
                if make_plot:
                    plot_cntr += 1
                conv_cntr += 1
                failed -= 1
                if converge_bcs and (conv_cntr >= conv_every_n or
                                prcnt_chng >= conv_every_pc):
                    
                    # converge boundary conditions on partial solution
                    self.ramp_base_bcs(intermediate=True,tolerance=0.1,static_bcs=static_bcs) #only converge if >10% diff in goal BC               
                    self.converge_mol_atomic_transition()
#                     self.converge_Ncol_sp() #MAYBE
                    conv_cntr = 0
                print("\r  Success %s:%.6e, delta:%.4g" %
                      (var, val_temp, flip*(val_temp-var_val)/var_val),
                       end="                                               ")
                self.last_print_rastered = True
                # update our system to partially ramped system
                var_val = val_temp
                if var_class == "system":
                    self.system.assign(var, var_val)
                elif var_class == "physics":
                    self.physics.assign(var, var_val)
                if make_plot:
                    # check if we should plot partial progress
                    if (prcnt_chng >= plot_every_pc and
                        plot_cntr >= plot_every_n):
                        max_sonic = max(max_sonic, self.windsoln.R_sp)
                        four_panel_plot(self.windsoln, ax,
                                        label=(f'{var_val:.2e}'),
                                       sub_sonic=True, past_rmin=True)
                        fig.tight_layout()
                        fig.canvas.draw()
                        plot_cntr = 0
                        prcnt_chng = 1.0
                    else:
                        prcnt_chng *= 1.+delta
                # Double delta if not ramping down faster than or equal to 50%
                if not (flip == -1 and delta >= 0.5):
                    delta *= 2
            if failed > 10:
                # Reset planet_params.inp to last sucessful state
                if var_class == "system":
                    self.inputs.write_planet_params(*self.system.system_tuple())
                elif var_class == "physics":
                    self.inputs.write_physics_params(*self.physics.physics_tuple())
                if expedite:
                    # return original flags
                    self.inputs.write_flags(*original_flag_tuple,integrate_out)
                print(f"\nERROR: Failing to converge {var}.")
                return 101
        print("\r  Final: ",end="\n")
        self.last_print_rastered = False
        # If did not plot last state of system do now
        if make_plot:
            if prcnt_chng != 1.0:
                four_panel_plot(self.windsoln, ax,
                                label=(f'{var_val:.2e}'),
                                sub_sonic=True, past_rmin=True)
            fig.tight_layout(pad=0.3)
            fig.suptitle(var)
            fig.subplots_adjust(bottom=0.3, top=0.9)
            fig.legend(bbox_to_anchor=(0.5, 0.0), loc='lower center', ncol=2)
            fig.canvas.draw()
            fig.canvas.flush_events()
        # Integrate inwards and outwards
        if expedite: #b/c expediting turned off outward integration before
            expedite_flag_tuple = self.windsoln.flags_tuple
            expedite_flag_tuple[3] = self.windsoln.bolo_heat_cool 
            expedite_flag_tuple[0] = 1
            self.inputs.write_flags(*expedite_flag_tuple,integrate_out) #user defined integrate out will override
        if integrate_out == True:
            self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out) 
        result = self.run_wind(verbose=verbose,calc_postfacto=False)
        # if (result == 0):
            # result =  #e.g., a new Ftot changes base ionization

        if result == 0:
            if converge_bcs:
                polish = self.polish_bcs(integrate_out,static_bcs)
                if polish == 0:
                    return 0
                if polish == 5:
                    self._normal_print("\nRamping successful, but polishing BCs to self consistency failed.")
                    return 5
            else:
                return 0
        elif result == 4:
            self._normal_print("\nRamping successful, but unable to integrate past sonic point. Option: Try polish_bcs().")
            return 4
        else:
            self._normal_print(f'\nERROR: Failure at the end game... result={result}')
            return 1
    

    def ramp_grav(self, system, delta=0.02, converge_bcs=False, make_plot=True,
                  verbose=False,
                  expedite=False, integrate_out=True, static_bcs=False):
        """
        Ramps planet mass and radius along lines of constant surface gravity with adaptive stepsizes.

        Args:
            system (system): System object with Mp, Rp, Mstar, semimajor, Ftot, Lstar in cgs units.
            delta (float, optional): Default stepsize. Defaults to 0.02.
            converge_bcs (bool, optional): If True, runs polish_bcs(), which can be costly but may improve likelihood of convergence. Defaults to False.
            make_plot (bool, optional): If True, plots temperature, velocity, density, and ionization fraction profiles at steps throughout the ramp. Defaults to True.
            expedite (bool, optional): If True, skips integrating out to improve speed. Defaults to False.
            integrate_out (bool, optional): If True, requires integrate out to R_cori at the end of the ramp. Defaults to True.
            static_bcs (bool, optional): If True, skips running ramp_base_bcs() when ramper is having difficulty converging. Useful when not wanting to use default BCs. Defaults to False.

        Returns:
            int: Status code.
                0 - Successfully ramped (and integrated out and/or converged BCs)
                101 - Failed to ramp to desired Mp, Rp
                1 - (Unusual) Successfully ramped to Mp, Rp then encountered trouble solving. Last working solution should be sufficient.
                4 - Successfully ramped to Mp, Rp, but unable to integrate out. Try running converge_Rmax() or integrate_out().
                5 - Successfully ramped to Mp, Rp, but unable to polish all BCs. See printout for more details.
        """
        var_Mp = self.system.value('Mp')
        var_Rp = self.system.value('Rp')
        var_sg = var_Mp/var_Rp**2
        srt_Mp = var_Mp
        srt_Rp = var_Rp
        srt_sg = var_sg
        end_Mp = system.value('Mp')
        end_Rp = system.value('Rp')
        end_sg = end_Mp/end_Rp**2
        prct_Mp = abs((end_Mp - srt_Mp)/end_Mp)
        prct_Rp = abs((end_Rp - srt_Rp)/end_Rp)
        print("\rRamping {:s} from {:.3e} to {:.3e} g AND "
              "{:s} from {:.3e} to {:.3e} cm."
              .format('Mp', srt_Mp, end_Mp, 'Rp', srt_Rp, end_Rp), end='\n')
        self.last_print_rastered = True

        if srt_Mp != end_Mp:
            slope = (end_sg/srt_sg-1.)/(end_Mp/srt_Mp-1.)
        else:
            slope = 0
        if (var_Mp == end_Mp or abs(var_Mp-end_Mp)/end_Mp < 1e-10):
            print("  {:s} already done.".format('Mp'), end='\n')
        if (var_Rp == end_Rp or abs(var_Rp-end_Rp)/end_Rp < 1e-10):
            print("  {:s} already done.".format('Rp'), end='\n')
        if ((var_Mp == end_Mp or abs(var_Mp-end_Mp)/end_Mp < 1e-10) and
            (var_Rp == end_Rp or abs(var_Rp-end_Rp)/end_Rp < 1e-10)):
            return 0
        # Make sure inputfile matches the planet's parameters and hasn't changed
        self.inputs.write_planet_params(*self.windsoln.planet_tuple)
        self.inputs.write_physics_params(*self.windsoln.physics_tuple)
        if expedite==True:
            # Turn off integrating inward and outward
            expedite_flag_tuple = self.windsoln.flags_tuple
            original_flag_tuple = [x for x in expedite_flag_tuple]
            expedite_flag_tuple[3] = self.windsoln.bolo_heat_cool
            expedite_flag_tuple[0] = 0
            self.inputs.write_flags(*expedite_flag_tuple,integrate_out=False)
        # Check if ramping up or down
        M_flip = 1
        if srt_Mp > end_Mp:
            M_flip *= -1
        R_flip = 1
        if srt_Rp > end_Rp:
            R_flip *= -1
        M_delta = delta*M_flip
        R_delta = delta*R_flip
        if make_plot:
            # Setup plots for real time analysis of ramping
            fig, ax = plt.subplots(2, 2)
            # Plot current state before ramping
            max_sonic = self.windsoln.R_sp
            four_panel_plot(self.windsoln, ax,
                            label=(f'({var_Mp:.2e}, {var_Rp:.2e})'),
                            sub_sonic=True, past_rmin=True)
            fig.tight_layout()
            fig.canvas.draw()
            # Use percentage change to show change
            # Every n steps to prevent clutter
            plot_cntr = 0
            plot_every_pc = 0.10  # percent change between plots
            plot_every_n = 5  # successful steps between plots
        # Use deepcopy of current system to ramp to final system
        temp = self.system.deepcopy()
        failed = 0
        prcnt_chng = 1.0
        conv_cntr = 0
        conv_every_pc = 0.25
        conv_every_n = 10
        while (var_Mp != end_Mp) or (var_Rp != end_Rp):
            self.ramp_base_bcs(intermediate=True,tolerance=0.1,static_bcs=static_bcs) #only converge if >10% diff in goal BC  
            if (var_Mp != end_Mp) and (var_Rp != end_Rp):
                # Ramp Mp and Rp along linear rate of surface gravity change
                temp_Mp = var_Mp*(1.+M_delta)
                if (M_flip*temp_Mp >= M_flip*end_Mp):
                    temp_Mp = end_Mp
                    temp_Rp = end_Rp
                temp_sg = slope*(temp_Mp/srt_Mp-1.)+1.
                temp_sg *= srt_sg
                temp_Rp = (temp_Mp/temp_sg)**(0.5)
                temp.assign('Mp', temp_Mp)
                temp.assign('Rp', temp_Rp)
                print("\r  Trying: {:s}:{:.6e} & {:s}:{:.6e}, M_delta:{:.4g}"
                      .format('Mp', temp_Mp, 'Rp', temp_Rp,
                              M_flip*(temp_Mp-var_Mp)/var_Mp),
                       end="                                               ")
                self.last_print_rastered = True
            elif var_Mp != end_Mp:
                # If we never needed to ramp Rp, ramp Mp linearly
                temp_Mp = var_Mp*(1.+M_delta)
                if (M_flip*temp_Mp >= M_flip*end_Mp):
                    temp_Mp = end_Mp
                temp.assign('Mp', temp_Mp)
                print("\r  Trying: {:s}:{:.6e}, M_delta:{:.4g}"
                      .format('Mp', temp_Mp, M_flip*(temp_Mp-var_Mp)/var_Mp),
                       end="                                               ")
                self.last_print_rastered = True
            elif var_Rp != end_Rp:
                # If we never needed to ramp Mp, ramp Rp linearly
                temp_Rp = var_Rp*(1.+R_delta)
                if (R_flip*temp_Rp >= R_flip*end_Rp):
                    temp_Rp = end_Rp
                temp.assign('Rp', temp_Rp)
                print("\r  Trying: {:s}:{:.6e}, M_delta:{:.4g}"
                      .format('Rp', temp_Rp, R_flip*(temp_Rp-var_Rp)/var_Rp),
                       end="                                               ")
                self.last_print_rastered = True
            else:
                print("\nERROR: should be impossible surf_grav ramp condition")
                return
            # Write ramped variables to input file and try updating relaxation
            self.inputs.write_planet_params(*temp.system_tuple())
            result = self.run_wind(expedite=True,calc_postfacto=False)
            if result != 0:
                failed += 1
                if var_Mp != end_Mp:
                    M_delta /= 2.
                else:
                    R_delta /= 2.
                # Try converging. Can be expensive, so only try every once in a while
                if failed == 4:
                    if static_bcs:
                        print("\n  ...Intermediate ramping BCs activated. Static_bcs=True, so will not ramp BCs (may affect ability to converge).")
                    else:
                        # self._raster_print(" ...Intermediate ramping BCs activated.\n")
                        print("\n  ...Intermediate ramping BCs activated.")
                    # self.converge_mol_atomic_transition()
                    self.ramp_base_bcs(static_bcs=static_bcs,tolerance=0.05) 
                    self.converge_mol_atomic_transition()
#                     self.converge_Ncol_sp()
            elif result == 2:
                print("\nERROR: Failed to copy windsoln to guess, not great.")
                return 2
            else: # Successfully relaxed with updated parameters
                if make_plot:
                    plot_cntr += 1
                conv_cntr += 1
                failed -= 1
                if converge_bcs and (conv_cntr >= conv_every_n or
                                prcnt_chng >= conv_every_pc):
                    # converge boundary conditions on partial solution
                    self.ramp_base_bcs(intermediate=True,tolerance=0.1,static_bcs=static_bcs) #only converge if >10% diff in goal BC
                    self.converge_mol_atomic_transition()
                    conv_cntr = 0
                # update our system to partially ramped system
                if (var_Mp != end_Mp) and (var_Rp != end_Rp):
                    print("\r  Success %s:%.6e & %s:%.6e, M_delta:%.4g"
                          %('Mp', temp_Mp, 'Rp', temp_Rp,
                            M_flip*(temp_Mp-var_Mp)/var_Mp),
                           end="                                           ")
                    self.last_print_rastered = True
                    var_Mp = temp_Mp
                    var_Rp = temp_Rp
                    self.system.assign('Mp', var_Mp)
                    self.system.assign('Rp', var_Rp)
                elif var_Mp != end_Mp:
                    print("\r  Success %s:%.6e, M_delta:%.4g"
                          %('Mp', temp_Mp, M_flip*(temp_Mp-var_Mp)/var_Mp),
                           end="                                           ")
                    self.last_print_rastered = True
                    var_Mp = temp_Mp
                    self.system.assign('Mp', var_Mp)
                elif var_Rp != end_Rp:
                    print("\r  Success %s:%.6e, R_delta:%.4g"
                          %('Rp', temp_Rp, R_flip*(temp_Rp-var_Rp)/var_Rp),
                           end="                                           ")
                    self.last_print_rastered = True
                    var_Rp = temp_Rp
                    self.system.assign('Rp', var_Rp)
                if make_plot:
                    # check if we should plot partial progress
                    if (prcnt_chng >= plot_every_pc and
                        plot_cntr >= plot_every_n):
                        max_sonic = max(max_sonic, self.windsoln.R_sp)
                        four_panel_plot(self.windsoln, ax,
                                        label=(f'({var_Mp:.2e}, {var_Rp:.2e})'),
                                        sub_sonic=True, past_rmin=True)
                        fig.tight_layout()
                        fig.canvas.draw()
                        plot_cntr = 0
                        prcnt_chng = 1.0
                    else:
                        if srt_Mp != end_Mp:
                            prcnt_chng *= 1.+M_delta
                        else:
                            prcnt_chng *= 1.+R_delta
                # Double delta if not ramping down faster than or equal to 50%
                if not (M_flip == -1 and M_delta >= 0.5):
                    M_delta *= 2
                if not (R_flip == -1 and R_delta >= 0.5):
                    R_delta *= 2
            if failed > 10:
                # Reset planet_params.inp to last successful state
                self.inputs.write_planet_params(*self.system.system_tuple())
                if expedite:
                    # return original flags
                    self.inputs.write_flags(*original_flag_tuple,integrate_out)
                self._normal_print("\nERROR: Failing to converge gravity ramp.")
                return 101
        print("\r  Final: ",end="\n")
        self.last_print_rastered = False
        # If did not plot last state of system do now
        if make_plot:
            if prcnt_chng != 1.0:
                four_panel_plot(self.windsoln, ax,
                                label=(f'({var_Mp:.2e}, {var_Rp:.2e})'),
                                sub_sonic=True, past_rmin=True)
            fig.tight_layout(pad=0.3)
            fig.suptitle('(Mp, Rp)')
            fig.subplots_adjust(bottom=0.3, top=0.9)
            fig.legend(bbox_to_anchor=(0.5, 0.0), loc='lower center', ncol=2)
            fig.canvas.draw()
            fig.canvas.flush_events()
        # Integrate inwards and outwards
        if expedite: #b/c expediting turned off outward integration before
            expedite_flag_tuple = self.windsoln.flags_tuple
            expedite_flag_tuple[3] = self.windsoln.bolo_heat_cool 
            expedite_flag_tuple[0] = 1
            self.inputs.write_flags(*expedite_flag_tuple,integrate_out) #user defined integrate out will override
        result = self.run_wind(verbose=verbose,calc_postfacto=False)

        if result == 0:
            if converge_bcs:
                polish = self.polish_bcs(integrate_out,static_bcs)
                if polish == 0:
                    return 0
                if polish == 5:
                    self._normal_print("\nRamping successful, but polishing BCs to self consistency failed.")
                    return 5
            else:
                return 0
        elif result == 4:
            self._normal_print("\nRamping successful, but unable to integrate past sonic point. Option: Try polish_bcs().")
            return 4
        else:
            self._normal_print(f'\nERROR: Failure at the end game... result={result}')
            return 1
        

    def ramp_star(self, system, delta=0.02, converge_bcs=True, make_plot=True,
                  expedite=False, integrate_out=True, static_bcs=False,verbose=False):
        """
        Ramps stellar mass (Mstar), semimajor axis (semimajor), and stellar bolometric luminosity (Lstar).
        If Mstar and semimajor axis change, ramps linearly along Hill radius rate of change.
        If semimajor axis and Lstar change, ramps linearly along optical flux (essentially along skin temperature since T_skin propto Fopt) rate of change.

        Args:
            system (system): System object that takes Mp, Rp, Mstar, semimajor, Ftot, Lstar in cgs units.
            delta (float, optional): Default stepsize. Defaults to 0.02. (Unlikely to need to change)
            converge_bcs (bool, optional): If True, runs polish_bcs(), which can be costly but may improve likelihood of convergence. Defaults to True.
            make_plot (bool, optional): If True, plots temperature, velocity, density, and ionization fraction profiles at steps throughout the ramp. Defaults to True.
            expedite (bool, optional): If True, skips integrating out to improve speed. Defaults to False.
            integrate_out (bool, optional): If True, requires integrate out to R_cori at the end of the ramp. Defaults to True.
                Note: R_cori will still need to be computed by running converge_Rmax().
            static_bcs (bool, optional): If True, skips running ramp_base_bcs() when ramper is having difficulty converging. Useful when not wanting to use default BCs. Defaults to False.

        Returns:
            int: Status code.
                0 - Successfully ramped (and integrated out and/or converged BCs)
                101 - Failed to ramp to desired Mstar, Lstar, semimajor
                1 - Successfully ramped to Mstar, Lstar, semimajor then encountered trouble solving. Last working solution should be sufficient (self.wpath+'saves/windsoln.csv').
                4 - Successfully ramped to Mstar, Lstar, semimajor but unable to integrate out. Try running converge_Rmax() or integrate_out().
                5 - Successfully ramped to Mstar, Lstar, semimajor but unable to polish all BCs. See printout for more details.
        """
        start = time.time()
        count = 0
        var_Mstar = self.system.value('Mstar')
        var_adist = self.system.value('semimajor')
        var_Lstar = self.system.value('Lstar')
        var_R_hill = var_adist/var_Mstar**(1./3.)
        var_Fopt  = var_Lstar/var_adist**2 #want to also keep this const
        srt_Mstar = var_Mstar
        srt_adist = var_adist
        srt_Lstar = var_Lstar
        srt_Fopt  = var_Fopt
        srt_R_hill = var_R_hill
        end_Mstar = system.value('Mstar')
        end_adist = system.value('semimajor')
        end_Lstar = system.value('Lstar')
        end_Fopt  = end_Lstar/end_adist**2
        end_R_hill = end_adist/end_Mstar**(1./3.)
        print("\rRamping {:s} from {:.3e} to {:.3e} AND "
              "{:s} from {:.3e} to {:.3e} AND {:s} from {:.3e} to {:.3e}."
              .format('Mstar', srt_Mstar, end_Mstar,
                      'semimajor', srt_adist, end_adist,
                     'Lstar', srt_Lstar, end_Lstar), end='\n')
        self.last_print_rastered = True
        if srt_Mstar != end_Mstar:
            slope = (end_R_hill/srt_R_hill-1.)/(end_Mstar/srt_Mstar-1.)
        else:
            slope = 0
        if (srt_Lstar != end_Lstar) and (srt_adist != end_adist):
            slope_F = (end_Fopt/srt_Fopt-1.)/(end_adist/srt_adist-1.)
        else:
            slope_F = 0
        #checking if already done
        if (var_Mstar == end_Mstar or
            abs(var_Mstar-end_Mstar)/end_Mstar < 1e-10):
            print("  {:s} already done.".format('Mstar'), end='\n')
        if (var_adist == end_adist or
            abs(var_adist-end_adist)/end_adist < 1e-10):
            print("  {:s} already done.".format('semimajor'), end='\n')
        if (var_Lstar == end_Lstar or
            abs(var_Lstar-end_Lstar)/end_Lstar < 1e-10):
            print("  {:s} already done.".format('Lstar'), end='\n')
        if ((var_Mstar == end_Mstar or
             abs(var_Mstar-end_Mstar)/end_Mstar < 1e-10) and
            (var_adist == end_adist or
             abs(var_adist-end_adist)/end_adist < 1e-10) and
            (var_Lstar == end_Lstar or
             abs(var_Lstar-end_Lstar)/end_Lstar < 1e-10)):
            return 0
        if static_bcs is None:
            static_bcs = self.static_bcs
        else:
            self.static_bcs = static_bcs
        # Make sure inputfile matches the planet's parameters and hasn't changed
        self.inputs.write_planet_params(*self.windsoln.planet_tuple)
        self.inputs.write_physics_params(*self.windsoln.physics_tuple)
        if expedite == True:
            # Turn off integrating inward and outward
            expedite_flag_tuple = self.windsoln.flags_tuple
            original_flag_tuple = [x for x in expedite_flag_tuple]
            expedite_flag_tuple[3] = self.windsoln.bolo_heat_cool
            expedite_flag_tuple[0] = 0
            self.inputs.write_flags(*expedite_flag_tuple,integrate_out=False)
        # Check if ramping up or down
        M_flip = 1
        if srt_Mstar > end_Mstar:
            M_flip *= -1
        R_flip = 1
        if srt_adist > end_adist:
            R_flip *= -1
        F_flip = 1
        if srt_Fopt > end_Fopt:
            F_flip *= -1
        L_flip = 1
        if srt_Lstar > end_Lstar:
            L_flip *= -1   
        M_delta = delta*M_flip
        R_delta = delta*R_flip
        F_delta = delta*F_flip
        L_delta = delta*L_flip
        if make_plot:
            # Setup plots for real time analysis of ramping
            fig, ax = plt.subplots(2, 2)
            # Plot current state before ramping
            max_sonic = self.windsoln.R_sp
            four_panel_plot(self.windsoln, ax,
                            label=(f'({var_Mstar:.2e}, {var_adist:.2e})'),
                            sub_sonic=True, past_rmin=True)
            fig.tight_layout()
            fig.canvas.draw()
            # Use percentage change to show change
            # Every n steps to prevent clutter
            plot_cntr = 0
            plot_every_pc = 0.10  # percent change between plots
            plot_every_n = 5  # successful steps between plots
        # Use deepcopy of current system to ramp to final system
        temp = self.system.deepcopy()
        failed = 0
        prcnt_chng = 1.0
        conv_cntr = 0
        conv_every_pc = 0.25
        conv_every_n = 10
        while (var_Mstar != end_Mstar) or (var_adist != end_adist) or (var_Lstar != end_Lstar):
            #If all variables need to be ramped
            if (var_Mstar != end_Mstar) and (var_adist != end_adist) and (var_Lstar != end_Lstar):
                # Ramp Mstar and adist along linear rate of Hill radius change
                temp_Mstar = var_Mstar*(1.+M_delta)
                if (M_flip*temp_Mstar >= M_flip*end_Mstar):
                    temp_Mstar = end_Mstar
                    temp_adist = end_adist
                    temp_Lstar = end_Lstar
                temp_R_hill = slope*(temp_Mstar/srt_Mstar-1.)+1.
                temp_R_hill *= srt_R_hill
                temp_adist = temp_R_hill*(temp_Mstar)**(1./3.)
                temp.assign('Mstar', temp_Mstar)
                temp.assign('semimajor', temp_adist)
                temp_Fopt = slope_F*(temp_adist/srt_adist-1.)+1.
                temp_Fopt *= srt_Fopt
                temp_Lstar = temp_Fopt*(temp_adist**2)
                temp.assign('Lstar', temp_Lstar)
                print("\r  Trying: {:s}:{:.6e} & {:s}:{:.6e} &  {:s}:{:.6e}, M_delta:{:.4g}"
                      .format('Mstar', temp_Mstar, 'semimajor', temp_adist,'Lstar', temp_Lstar,
                              M_flip*(temp_Mstar-var_Mstar)/var_Mstar),
                       end="                                                                          ")
                self.last_print_rastered = True
            #If bolometric luminosity is constant, but M* and a are not
            elif (var_Mstar != end_Mstar) and (var_adist != end_adist) and (abs(var_Lstar-end_Lstar)/end_Lstar < 1e-10):
                # Ramp Mstar and adist along linear rate of Hill radius change
                temp_Mstar = var_Mstar*(1.+M_delta)
                if (M_flip*temp_Mstar >= M_flip*end_Mstar):
                    temp_Mstar = end_Mstar
                    temp_adist = end_adist
                temp_R_hill = slope*(temp_Mstar/srt_Mstar-1.)+1.
                temp_R_hill *= srt_R_hill
                temp_adist = temp_R_hill*(temp_Mstar)**(1./3.)
                temp.assign('Mstar', temp_Mstar)
                temp.assign('semimajor', temp_adist)
                print("\r  Trying: {:s}:{:.6e} & {:s}:{:.6e}, M_delta:{:.4g}"
                      .format('Mstar', temp_Mstar, 'semimajor', temp_adist,
                              M_flip*(temp_Mstar-var_Mstar)/var_Mstar),
                       end="                                                    ")
                self.last_print_rastered = True
            #If M* is const, but L* and a are not
            elif (abs(var_Mstar-end_Mstar)/end_Mstar < 1e-10) and (var_adist != end_adist) and (var_Lstar != end_Lstar):
                # Ramp Mstar and adist along linear rate of Hill radius change
                temp_adist = var_adist*(1.+R_delta)
                if (R_flip*temp_adist >= R_flip*end_adist):
                    temp_adist = end_adist
                    temp_Lstar = end_Lstar
                temp_Fopt = slope_F*(temp_adist/srt_adist-1.)+1.
                temp_Fopt *= srt_Fopt
                temp_Lstar = temp_Fopt*(temp_adist**2) #will this be going in the right direction? Yes, should be
                temp.assign('semimajor', temp_adist)
                temp.assign('Lstar', temp_Lstar)
                print("\r  Trying: {:s}:{:.6e} & {:s}:{:.6e}, a_delta:{:.4g}"
                      .format('Lstar', temp_Lstar, 'semimajor', temp_adist,
                              R_flip*(temp_adist-var_adist)/var_adist),
                       end="                                                                            ") 
                self.last_print_rastered = True
            #If semimajor is const, but M* and L* are not. These values are independent, but this just covers this case
            elif (var_Mstar!=end_Mstar) and (abs(var_adist-end_adist)/end_adist < 1e-10) and (var_Lstar != end_Lstar):
                # If we never needed to ramp adist, ramp Lstar linearly
                temp_Lstar = var_Lstar*(1.+L_delta)
                if (L_flip*temp_Lstar >= L_flip*end_Lstar):
                    temp_Lstar = end_Lstar
                temp.assign('Lstar', temp_Lstar)
                # If we never needed to ramp adist, ramp Mstar linearly
                temp_Mstar = var_Mstar*(1.+M_delta)
                if (M_flip*temp_Mstar >= M_flip*end_Mstar):
                    temp_Mstar = end_Mstar
                temp.assign('Mstar', temp_Mstar)
                print("\r  Trying: {:s}:{:.6e}, L_delta:{:.4g}; {:s}:{:.6e}, M_delta:{:.4g}"
                      .format('Lstar', temp_Lstar,L_flip*(temp_Lstar-var_Lstar)/var_Lstar,
                              'Mstar', temp_Mstar,
                              M_flip*(temp_Mstar-var_Mstar)/var_Mstar),
                       end="                                                                ") 
                self.last_print_rastered = True
           #If only M* needs to be ramped
            elif (var_Mstar != end_Mstar) and (abs(var_adist-end_adist)/end_adist < 1e-10) and (abs(var_Lstar-end_Lstar)/end_Lstar < 1e-10):
                # If we never needed to ramp adist, ramp Mstar linearly
                temp_Mstar = var_Mstar*(1.+M_delta)
                if (M_flip*temp_Mstar >= M_flip*end_Mstar):
                    temp_Mstar = end_Mstar
                temp.assign('Mstar', temp_Mstar)
                print("\r  Trying: {:s}:{:.6e}, M_delta:{:.4g}"
                      .format('Mstar', temp_Mstar,
                              M_flip*(temp_Mstar-var_Mstar)/var_Mstar),
                       end="                                               ")
                self.last_print_rastered = True
            #if only semimajor needs to be ramped
            elif (abs(var_Mstar-end_Mstar)/end_Mstar < 1e-10) and (var_adist != end_adist) and (abs(var_Lstar-end_Lstar)/end_Lstar < 1e-10):
                # If we never needed to ramp Mstar, ramp adist linearly
                temp_adist = var_adist*(1.+R_delta)
                if (R_flip*temp_adist >= R_flip*end_adist):
                    temp_adist = end_adist
                temp.assign('semimajor', temp_adist)
                print("\r  Trying: {:s}:{:.6e}, a_delta:{:.4g}"
                      .format('semimajor', temp_adist,
                              R_flip*(temp_adist-var_adist)/var_adist),
                       end="                                               ")
                self.last_print_rastered = True
                self.ramp_base_bcs(intermediate=True,tolerance=0.01,static_bcs=static_bcs)
            #if only L* needs to be ramped
            elif (abs(var_Mstar-end_Mstar)/end_Mstar < 1e-10) and (abs(var_adist-end_adist)/end_adist < 1e-10) and (var_Lstar != end_Lstar):
                # If we never needed to ramp adist, ramp Lstar linearly
                temp_Lstar = var_Lstar*(1.+L_delta)
                if (L_flip*temp_Lstar >= L_flip*end_Lstar):
                    temp_Lstar = end_Lstar
                temp.assign('Lstar', temp_Lstar)
                print("\r  Trying: {:s}:{:.6e}, L_delta:{:.4g}"
                      .format('Lstar', temp_Lstar,
                              L_flip*(temp_Lstar-var_Lstar)/var_Lstar),
                       end="                                               ")
                self.last_print_rastered = True
            else:
                self._normal_print("\n ERROR: should be impossible surf_grav ramp condition")
                return 1
            # Write ramped variables to input file and try updating relaxation
            self.inputs.write_planet_params(*temp.system_tuple())
            result = self.run_wind(expedite=True,verbose=verbose,calc_postfacto=False)
            fail=0
            while result == 4:
                fail+=1
                print(f'   Temporarily increasing Ncol_sp for numerical integration reasons. Failure {fail:d}',
                                   end='                                                                          ')
                self.windsoln.bcs_tuple[5][:] = self.windsoln.Ncol_sp*1.2 
                self.inputs.write_bcs(*self.windsoln.bcs_tuple)
                if fail > 10:
                    self._normal_print("\nERROR: Failed to integrate outwards too many times. ")
                    return 1
                result = self.run_wind(expedite=True, calc_postfacto=False)

            if result == 1:  #too many iterations during relaxation, try smaller stepsize
                failed += 1
                if var_Mstar != end_Mstar:
                    M_delta /= 2.
                if var_adist != end_adist:
                    R_delta /= 2.
                if var_Lstar != end_Lstar:
                    L_delta /= 2.
                # Try converging. Can be expensive, so only do if really stuck.
                if failed == 4:
                    count += 1
                    if not static_bcs:
                        # Converge boundary conditions on partial solution
                        print("\n  ...Intermediate ramping BCs activated. Static_bcs=True, so will not ramp BCs (may affect ability to converge).")
                    else:
                        # self._raster_print("  ...Intermediate ramping BCs activated (Instance {count:.0f}).\n")
                        print("\n  ...Intermediate ramping BCs activated.")
                    self.converge_Ncol_sp(expedite=True,quiet=True)
                    self.converge_Ys_rmin(quiet=True)
                    self.ramp_base_bcs(static_bcs=static_bcs,tolerance=0.05) 
                    self.converge_mol_atomic_transition()
            elif result == 2:
                self._normal_print("\nERROR: Failed to copy windsoln to guess. Not great.")
                return 2
            elif result == 0: # Successfully relaxed with updated parameters
                if make_plot:
                    plot_cntr += 1
                conv_cntr += 1
                failed -= 1
                if converge_bcs and (conv_cntr >= conv_every_n or
                                prcnt_chng >= conv_every_pc):
                    # converge boundary conditions on partial solution
                    # First update atmosphere to update Rmin location
                    self.converge_mol_atomic_transition()
                    self.ramp_base_bcs(intermediate=True,tolerance=0.05,static_bcs=static_bcs) #only converge if >5% diff in goal BC
                    conv_cntr = 0
                # update our system to partially ramped system
                if (var_Mstar != end_Mstar) and (var_adist != end_adist) and (var_Lstar != end_Lstar):
                    print("\r  Success %s:%.6e & %s:%.6e & %s:%.6e, M_delta:%.4g"
                          %('Mstar', temp_Mstar, 'semimajor', temp_adist, 'Lstar', temp_Lstar,
                            M_flip*(temp_Mstar-var_Mstar)/var_Mstar),
                           end="                                                       ")
                    self.last_print_rastered = True
                    var_Mstar = temp_Mstar
                    var_adist = temp_adist
                    var_Lstar = temp_Lstar
                    self.system.assign('Mstar', var_Mstar)
                    self.system.assign('Lstar', var_Lstar)
                    self.system.assign('semimajor', var_adist)
                elif (var_Mstar != end_Mstar) and (var_adist != end_adist):
                    print("\r  Success %s:%.6e & %s:%.6e, M_delta:%.4g"
                          %('Mstar', temp_Mstar, 'semimajor', temp_adist,
                            M_flip*(temp_Mstar-var_Mstar)/var_Mstar),
                           end="                                           ")
                    self.last_print_rastered = True
                    var_Mstar = temp_Mstar
                    var_adist = temp_adist
                    self.system.assign('Mstar', var_Mstar)
                    self.system.assign('semimajor', var_adist)
                elif (var_Lstar != end_Lstar) and (var_adist != end_adist):
                    print("\r  Success %s:%.6e & %s:%.6e, M_delta:%.4g"
                          %('Lstar', temp_Lstar, 'semimajor', temp_adist,
                            L_flip*(temp_Lstar-var_Lstar)/var_Lstar),
                           end="                                           ")
                    self.last_print_rastered = True
                    var_Lstar = temp_Lstar
                    var_adist = temp_adist
                    self.system.assign('Lstar', var_Lstar)
                    self.system.assign('semimajor', var_adist)
                elif (var_Lstar != end_Lstar) and (var_Mstar != end_Mstar):
                    print("\r  Success %s:%.6e & %s:%.6e, M_delta:%.4g"
                          %('Lstar', temp_Lstar, 'Mstar', temp_Mstar,
                            M_flip*(temp_Mstar-var_Mstar)/var_Mstar),
                           end="                                                ")
                    self.last_print_rastered = True
                    var_Mstar = temp_Mstar
                    var_Lstar = temp_Lstar
                    self.system.assign('Mstar', var_Mstar)
                    self.system.assign('Lstar', var_Lstar)
                elif var_Mstar != end_Mstar:
                    print("\r  Success %s:%.6e, M_delta:%.4g"
                          %('Mstar', temp_Mstar,
                            M_flip*(temp_Mstar-var_Mstar)/var_Mstar),
                           end="                                           ")
                    self.last_print_rastered = True
                    var_Mstar = temp_Mstar
                    self.system.assign('Mstar', var_Mstar)
                elif var_adist != end_adist:
                    print("\r  Success %s:%.6e, R_delta:%.4g"
                          %('semimajor', temp_adist,
                            R_flip*(temp_adist-var_adist)/var_adist),
                           end="                                           ")
                    self.last_print_rastered = True
                    var_adist = temp_adist
                    self.system.assign('semimajor', var_adist)
                elif var_Lstar != end_Lstar:
                    print("\r  Success %s:%.6e, L_delta:%.4g"
                          %('Lstar', temp_Lstar,
                            L_flip*(temp_Lstar-var_Lstar)/var_Lstar),
                           end="                                           ")
                    self.last_print_rastered = True
                    var_Lstar = temp_Lstar
                    self.system.assign('Lstar', var_Lstar)
                if make_plot:
                    # check if we should plot partial progress
                    if (prcnt_chng >= plot_every_pc and
                        plot_cntr >= plot_every_n):
                        max_sonic = max(max_sonic, self.windsoln.R_sp)
                        four_panel_plot(self.windsoln, ax,
                                        label=(f'({var_Mstar:.2e}, '
                                               f'{var_adist:.2e})'),
                                        sub_sonic=True, past_rmin=True)
                        fig.tight_layout()
                        fig.canvas.draw()
                        plot_cntr = 0
                        prcnt_chng = 1.0
                    else:
                        if srt_Mstar != end_Mstar:
                            prcnt_chng *= 1.+M_delta
                        else:
                            prcnt_chng *= 1.+R_delta
                # Double delta if not ramping down faster than or equal to 50%
                if not (M_flip == -1 and M_delta >= 0.5):
                    M_delta *= 2
                if not (R_flip == -1 and R_delta >= 0.5):
                    R_delta *= 2
                if not (L_flip == -1 and L_delta >= 0.5):
                    L_delta *= 2
            if failed > 10:
                # Reset planet_params.inp to last sucessful state
                self.inputs.write_planet_params(*self.system.system_tuple())
                if expedite:
                    # return original flags
                    self.inputs.write_flags(*original_flag_tuple,integrate_out)
                self._normal_print("\nERROR: Failing to converge on star ramp.")
                return 101
        print("\r  Final: ",end="\n") 
        self.last_print_rastered = False
        # If did not plot last state of system do now
        if make_plot:
            if prcnt_chng != 1.0:
                four_panel_plot(self.windsoln, ax,
                                label=(f'({var_Mstar:.2e}, {var_adist:.2e})'),
                                sub_sonic=True, past_rmin=True)
            fig.tight_layout(pad=0.3)
            fig.suptitle('(Mstar, semimajor)')
            fig.subplots_adjust(bottom=0.3, top=0.9)
            fig.legend(bbox_to_anchor=(0.5, 0.0), loc='lower center', ncol=2)
            fig.canvas.draw()
            fig.canvas.flush_events()
        # Integrate inwards and outwards
        if expedite: #b/c expediting turned off outward integration before
            expedite_flag_tuple = self.windsoln.flags_tuple
            expedite_flag_tuple[3] = self.windsoln.bolo_heat_cool 
            expedite_flag_tuple[0] = 1
            self.inputs.write_flags(*expedite_flag_tuple,integrate_out) #user defined integrate out will override
        result = self.run_wind(calc_postfacto=False)

        if result == 0:
            if converge_bcs:
                polish = self.polish_bcs(integrate_out,static_bcs)
                if polish == 0:
                    return 0
                if polish == 5:
                    self._normal_print("\nRamping successful, but polishing BCs to self consistency failed.")
                    return 5
            else:
                return 0
        elif result == 4:
            self._normal_print("\nRamping successful, but unable to integrate past sonic point. Option: Try polish_bcs().")
            return 4
        else:
            self._normal_print(f'\nERROR: Failure at the end game... result={result}')
            return 1
    
    
#Metals functions    
    def calc_metallicity(self, metals_list=None, Z=1):
        """
        Returns an array of the Lodders (2009) Z x solar metallicity MASS fractions for the metals in metals_list.
        Mass fractions must sum to 1, so the difference from 1 is added to the hydrogen mass fraction (always at index 0 in the array).

        Args:
            metals_list (list of str): List of metals, e.g., ['H I', 'He I', 'Mg II'].
            Z (float): Multiple of solar metallicity.

        Returns:
            np.ndarray: Array of mass fractions for each species in metals_list.
        """
        if metals_list is None:
            metals_list = self.windsoln.species_list
        self.metals = metal_class(self.windsoln, workdir=self.workdir)
        return self.metals.metallicity(metals_list,Z)
        
    
    def add_metals(self, desired_species_list, Z=1, custom_mfs=[], Ncol_sp_tot=0, 
                   integrate_out=True, converge_Ncol_sp=True):
        """
        Adds NEW metals to existing solutions. To ramp mass fractions or metallicity of species already in the solution, use ramp_metallicity(). Skips adding if species is already present. This function will converge to a self-consistent Ncol_sp for each species at the final step if converge_Ncol_sp=True.
        On success, also sets the base neutral fractions of species ionized at the base to their self-consistent photoionization equilibrium value (see converge_Ys_rmin()).

        Args:
            desired_species_list (list of str): List of all species desired in the solution. Give element + ionization state (e.g., 'HI', 'h1', 'h I' for neutral hydrogen).
            Z (float, optional): Metallicity in units of solar metallicity. Defaults to 1.
            custom_mfs (list or array, optional): User-specified mass fractions. Defaults to [].
            Ncol_sp_tot (int, optional): Total sonic point column density across all species. Defaults to 0.
            integrate_out (bool, optional): If True, integrates past sonic point to Coriolis radius. Defaults to True.
            converge_Ncol_sp (bool, optional): If True, converges Ncol_sp for each species. Defaults to True.

        Returns:
            int: Status code. 0 for success, other values for failure modes.
            
        """
        self.metals = metal_class(self.windsoln, workdir=self.workdir)

        desired_species = desired_species_list
        McAtom.formatting_species_list(desired_species)
        #check whether these species are in the Verner list in McAstro
        skips = np.array([], dtype=int)
        for i in range(len(desired_species)):
            check_species = desired_species[i]
            try:
                McAtom.atomic_species(check_species).mass
            except IndexError:
                self._normal_print("%s is not currently available in Wind-AE. Skipping." %check_species)
                skips = np.append(skips,int(i))
        desired_species = np.delete(desired_species,skips)
        unspaced_desired_list = [sp.replace(' ','') for sp in desired_species]

        #If user defined custom mass fractions, use those values
        unspaced_current_list = [sp.replace(' ','') for sp in self.windsoln.species_list]
        new_species = np.setdiff1d(unspaced_desired_list,
                                   unspaced_current_list,
                                  assume_unique=True)
        
        if len(custom_mfs) > 0: 
            if len(custom_mfs) != (len(unspaced_current_list)+len(new_species)):
                sys.exit("ERROR: Mass fraction and species list must be the same length.")
            el_list = self.windsoln.element_list
            indexes = [el_list.index(x) for x in set(el_list)]
            HX_sum = sum(np.array(custom_mfs)[indexes])
            if np.round(HX_sum,5) != 1:
                print('WARNING: Total Mass Fraction for unique elements must sum to 1. sum(ZX) = %.3f' %HX_sum)
            # if np.round(np.sum(custom_mfs),5) != 1:
            #     self._normal_print('WARNING: Total Mass Fraction must sum to 1. sum(ZX) = %.3f' %np.sum(custom_mfs))
            species_mf_dict = dict(zip(unspaced_desired_list,custom_mfs))


        
        self.metals = metal_class(self.windsoln, workdir=self.workdir)
        self.metals.add_species_to_guess(new_species)
        if self._solve_with_new_species()==0:
            self._raster_print("Metals added to guess, now ramping mass fractions.")
            #setting mass fractions to multiple of solar Z or to custom values
            if len(custom_mfs)==0:
                goal_mfs = self.metals.metallicity(self.windsoln.species_list,1)
            else:
                goal_mfs=[]
                for sp in self.windsoln.species_list:
                    goal_mfs = np.append(goal_mfs,species_mf_dict[sp])
            
            if self._ramp_new_mfs(np.array(goal_mfs, dtype=float)) != 0:
                self._normal_print(f"\nStruggling to substep towards goal mass fracs: \nCurrent: {self.windsoln.HX} \nGoal: {goal_mfs}")
                self._normal_print("Hint: Try polish_bcs(converge_Rmax=False) then running sim.ramp_metallicity() again.")
                return 1

            if Z>1:
                self._normal_print(f"Metals successfully added in at Z=1. Ramping to Z={Z}.")
                return self.ramp_metallicity(Z=Z,integrate_out=integrate_out,
                                            converge_Ncol_sp=converge_Ncol_sp)
            elif integrate_out==True:
                if converge_Ncol_sp==True:
                    self._normal_print("Successfully ramped mass fracs. Integrating out & converging Ncol_sp...")
                    if self.converge_Rmax(final_converge_Ncol=converge_Ncol_sp) != 0:
                        return 4
                    else:
                        result = self.converge_Ys_rmin(quiet=True)
                        return result
                if converge_Ncol_sp==False:
                    self.inputs.write_flags(*self.windsoln.flags_tuple,
                                            integrate_out=True)
                    self._normal_print("Successfully ramped mass fractions. Integrating out, but not converging Ncol_sp.")
                    if self.run_wind(calc_postfacto=False) != 0:
                        return 4
                    else:
                        result = self.converge_Ys_rmin(quiet=True)
                        return result
            else:
                if converge_Ncol_sp==True:
                    self._normal_print("Successfully ramped mass fracs. Converging Ncol_sp, but not integrating out...")
                    self.converge_Ncol_sp()
                    result = self.converge_Ys_rmin(quiet=True)
                    return result
                else:
                    self._raster_print("Successfully ramped mass fractions.")
                    result = self.converge_Ys_rmin(quiet=True)
                    return result
        else:
            self._normal_print("\nFailed to add new species, even after raising Ncol_sp. Try polishing solution before adding metals.")
            return 1


    def _solve_with_new_species(self):
        """
        Solves for the solution with new species at trace abundance (called by add_metals() after
        metals.add_species_to_guess()). Tries, in order:
            1. a raised Ncol_sp (x20, but capped at sum(Ncol_sp) = 0.8), since low Ncol_sp converges slowly
            2. the original Ncol_sp
            3. progressively higher Ncol_sp, as a last resort

        Returns:
            int: 0 if successful, 1 if every Ncol_sp failed.
        """
        Ncol_tot = np.sum(self.windsoln.Ncol_sp)
        # Raising far past sum(Ncol_sp) ~ 1 makes the sonic point optically thick, which is a very
        # different wind and can take more than ITMAX iterations to reach.
        factor = min(20, 0.8/Ncol_tot)
        tried = [1]
        if factor > 1:
            if self.raise_Ncol_sp(by_factor=factor) in (0, 4): # 4 = relaxed, but failed to integrate outward
                return 0
            tried.append(factor)
            self._raster_print("Could not raise Ncol_sp to increase speed of convergence. Trying original Ncol_sp.")
        if self.run_wind(expedite=True) == 0:
            return 0
        # windsoln is unchanged by failed runs, so each factor is relative to the original Ncol_sp
        for factor in sorted({2, 5, 10, 20, max(20, 0.8/Ncol_tot)}):
            if factor in tried:
                continue
            self._raster_print(f"Failed to add new species. Retrying with Ncol_sp x{factor:.3g}.")
            if self.raise_Ncol_sp(by_factor=factor, expedite=True) == 0:
                return 0
        return 1


    def _ramp_new_mfs(self, goal_mfs, Ncol_tots=(0.5, 1.5, 5.0)):
        """
        Ramps mass fractions from the current solution to goal_mfs (called by add_metals()). Tries a
        direct jump, then 10% steps that are halved upon failure. If still stuck, repeats from the
        last good solution with a higher total Ncol_sp.

        Args:
            goal_mfs (np.ndarray): Goal mass fraction of each species in windsoln.species_list.
            Ncol_tots (tuple of float): Values of sum(Ncol_sp) to try, in units of 1e17 cm^-2. The
                first is an arbitrary value that works well for ramping.

        Returns:
            int: 0 if successful, 1 if failed at every Ncol_tot.
        """
        ratio = goal_mfs/self.windsoln.atomic_masses
        goal_nfs = ratio/sum(ratio)
        # Chain species (e.g. Ne I + Ne II) share one element slot; summing all HX slots would
        # double-count them and push H low, so normalize H over *unique* elements.
        el = self.windsoln.element_list
        unique_non_H_idx = [i for i, e in enumerate(el) if e != 'H' and el.index(e) == i]
        full_delta = goal_mfs - self.windsoln.HX

        for n, Ncol_tot in enumerate(Ncol_tots):
            if n > 0:
                self._normal_print(f"Mass fraction ramp is stuck. Retrying with higher total Ncol_sp = {Ncol_tot:.1f}e17 cm^-2.")
            # Move on to a higher Ncol_sp quickly; only take very small steps at the last one
            max_fails = 8 if n == len(Ncol_tots)-1 else 3
            self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                                  Ncol_tot*goal_nfs,
                                  self.windsoln.bcs_tuple[-1])
            #Attempting to jump in 1 step to goal mass fractions (usually works)
            self.inputs.write_physics_params(goal_mfs, *self.windsoln.physics_tuple[1:])
            if self.run_wind(expedite=True,calc_postfacto=False) == 0:
                return 0
            self._normal_print("Failed to ramp mass fracs directly to goal. Taking 10% steps. ")
            percent = 0.1
            failed = 0
            while np.max(np.abs((goal_mfs - self.windsoln.HX)/goal_mfs)) > 1e-4:
                self._raster_print(f'Max. fractional difference from goal: {np.max(np.abs((goal_mfs - self.windsoln.HX)/goal_mfs)):.3f}')
                # Clamp step so we never overshoot the goal.
                remaining = goal_mfs - self.windsoln.HX
                delta_mfs = percent*full_delta
                delta_mfs = np.where(np.abs(delta_mfs) > np.abs(remaining), remaining, delta_mfs)
                step_mfs = self.windsoln.HX + delta_mfs
                step_mfs[0] = 1.0 - sum(step_mfs[unique_non_H_idx])
                self.inputs.write_physics_params(step_mfs, *self.windsoln.physics_tuple[1:])
                if self.run_wind(expedite=True,calc_postfacto=False) == 0:
                    failed = 0
                    continue
                failed += 1
                if failed > max_fails:
                    break
                percent /= 2
                self._raster_print(f'   Fail {failed}: Trying smaller stepsize (x{percent:.3g})')
            else:
                return 0
        # Leave the input files consistent with the last good solution
        self.inputs.write_bcs(*self.windsoln.bcs_tuple)
        self.inputs.write_physics_params(*self.windsoln.physics_tuple)
        return 1


    def remove_metals(self, remove_species_list, run_wind=True):
        """
        Removes a metal from the list. Note: Helium will take a significant amount of time to remove, so it is advisable to ramp directly to your desired solution from an existing pure-H solution.

        Args:
            remove_species_list (list of str): List of species to remove.
            run_wind (bool, optional): If True, runs wind relaxation after removal. Defaults to True.

        Returns:
            None
        """
        self.metals = metal_class(self.windsoln, workdir=self.workdir)
        try:
            self.metals.remove_species_from_guess(remove_species_list)
#             self.windsoln.nspecies -= len(remove_species_list)
            # self.load_planet(self.wpath+'inputs/guess.inp',calc_postfacto=False,
            #                  print_atmo=False,print_warnings=False)
        except ValueError:
            self._normal_print('\nOne or more of the species you are attempting to remove is not present in simulation.')
            return 1
        if run_wind == True:
            if self.run_wind(expedite=True,calc_postfacto=False) != 0:
                warning = '''WARNING: Running sim with reduced number of species was unsuccessful.
                Consider reloading original solution and manually ramping down to 0 the mass 
                fractions of the species you want to remove. Recall that total mass fraction 
                must sum to 1.
                '''
                self._normal_print(warning)
            else:
                self._normal_print("\n"+','.join('%s' %sp for sp in remove_species_list)+" removed and new windsoln generated.")         
        return

    def ramp_metallicity(self, Z=1, custom_mfs=[], static_bcs=False,
                        integrate_out=True, converge_Ncol_sp=True, polish_bcs=False):
        """
        Ramps up the metallicity of the species present in the simulation. Can ramp in multiples of solar Z or set custom mass fractions.

        Args:
            Z (float, optional): Multiples of Lodders (2008) solar metallicity. Defaults to 1.
            custom_mfs (list of float, optional): Custom mass fractions. If empty, defaults to Z. If not empty, uses custom_mfs. Defaults to [].
            static_bcs (bool, optional): If True, does not ramp lower boundary conditions (may affect convergence). Defaults to False.
            integrate_out (bool, optional): If True, integrates outwards past the sonic point to the Coriolis radius. Defaults to True.
            converge_Ncol_sp (bool, optional): If True, attempts to converge the Ncol_sp parameter to self-consistency after solving (if integrate_out=False). Defaults to True.
            polish_bcs (bool, optional): If True, polishes all boundary conditions after solving. Defaults to False.

        Returns:
            int: Status code. 0 for success, other values for failure modes.
        """
        if static_bcs is None:
            static_bcs = self.static_bcs
        else:
            self.static_bcs = static_bcs
        goal_Z = Z
        if goal_Z >= 10:
            if int(self.windsoln.flags_tuple[6]) == 1:
                self._normal_print("WARNING: Free-free and recombination cooling are on. These scale strongly with metallicity, ramping metals may be more expensive and may fail.\n"
                                "         If it fails, try turn_off_[freefree/recombo]_cool(), then ramp metals, then turn_on_[freefree/recombo]_cool().")
        if goal_Z >= 100:
            self._normal_print("Note: For high metallicities, consider increasing mean molecular weight (molec_adjust).")
            # self._normal_print("\n")
        
        self.metals = metal_class(self.windsoln)
        if len(custom_mfs) != 0:
            if len(custom_mfs) != len(self.windsoln.species_list):
                sys.exit("ERROR: Mass fraction and species list must be the same length.")
            el_list = self.windsoln.element_list
            indexes = [el_list.index(x) for x in set(el_list)]
            HX_sum = sum(np.array(custom_mfs)[indexes])
            if np.round(HX_sum,5) != 1:
                print('WARNING: Total Mass Fraction for unique elements must sum to 1. sum(ZX) = %.3f' %HX_sum)
            # if np.round(np.sum(custom_mfs),5) != 1:
            #     self._normal_print('WARNING: Total Mass Fraction must sum to 1. sum(ZX) = %.3f \n' %np.sum(custom_mfs))
            self._normal_print("NOTE: Goal mass fractions will override any goal Z metallicity provided.")
            goal_mass_fracs = custom_mfs
            
            current_HX = np.copy(self.windsoln.HX)
            ratio = goal_mass_fracs/self.windsoln.atomic_masses
            goal_nfs = ratio/sum(ratio)
            if goal_nfs[0] < 0.5:
                self._normal_print("NOTE: Secondary ionization calcs assume H is the dominant species, therefore may not be accurate.")
            self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                                 0.5*goal_nfs, #an arbitrary value that works well for ramping
                                 self.windsoln.bcs_tuple[-1])
            self.inputs.write_physics_params(goal_mass_fracs,*self.windsoln.physics_tuple[1:])
            self._raster_print(f' Goal {goal_mass_fracs}: Attempting {goal_mass_fracs}')
            if self.run_wind(expedite=True,calc_postfacto=False) == 0:
                self._normal_print(f'Mass fractions successfully ramped to: {self.windsoln.HX}')
                if integrate_out == True:
                    print("  Integrating out and attempting to converge Ncol_sp...")
                    return self.converge_Rmax()
                elif (integrate_out == False) & (converge_Ncol_sp==True):
                    print("  Attempting to converge Ncol_sp...")
                    self.converge_Ncol_sp(expedite=False,quiet=True)
                    result = self.converge_Ys_rmin(quiet=True)
                    return result
                elif converge_Ncol_sp == False:
                    print("Note: Ncol_sp has not been converged to self-consistency.")
                    return 0
            else:
                self._raster_print(' Taking smaller steps...')
                percent = 0.2
                delta = np.copy(goal_mass_fracs - self.windsoln.HX )
                while np.max(np.abs((goal_mass_fracs - self.windsoln.HX)/self.windsoln.HX)) > 1e-4: #each step covers 20% of the gap, so ~40 steps to 1e-4               
                    # Refresh delta each iteration so it stays current with HX,
                    # then clamp to the remaining gap so we never overshoot.
                    delta = goal_mass_fracs - self.windsoln.HX
                    proposed = percent * delta
                    overshoot_mask = np.abs(proposed) > np.abs(delta)
                    if np.any(overshoot_mask):
                        proposed = np.where(overshoot_mask, delta, proposed)
                    step_mfs = self.windsoln.HX + proposed
                    self._raster_print(f' Goal {goal_mass_fracs}: Attempting {step_mfs}')
                    ratio = (step_mfs/self.windsoln.atomic_masses)
                    step_nfs = ratio/sum(ratio)
                    self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                                         0.5*step_nfs, #an arbitrary value that works well for ramping
                                         self.windsoln.bcs_tuple[-1]) 
                    self.inputs.write_physics_params(step_mfs,*self.windsoln.physics_tuple[1:])
                 
                    fail = 0
                    while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                        fail+=1
                        if fail==3:
                            print("  ...Intermediate BC ramping activated.",
                                  self.converge_mol_atomic_transition(),self.ramp_base_bcs(intermediate=True,static_bcs=static_bcs,tolerance=0.05))     
                            self.raise_Ncol_sp(by_factor=10)                    
                        step = self.windsoln.HX + proposed/(fail+1)
                        self._raster_print(f'  Fail {fail:d}: Attempting {step}')
                        self.inputs.write_physics_params(step,
                                                         *self.windsoln.physics_tuple[1:]) 
                        if fail>10:
                            self._normal_print(f"Failed to ramp mass fractions. Current: {self.windsoln.HX}."
                                  f" Goal: {custom_mfs}")
                            return 1
                self._normal_print(f'Mass fractions successfully ramped to: {self.windsoln.HX}')
                
        else: 
            start_Z = self.windsoln.current_metallicity()
            print("Starting metallicity: %d xSolar"%start_Z)
            #Guess for Ncol_sp during the ramp: the loaded solution's (ideally self-consistent) Ncol_sp,
            #scaled by each species' change in number fraction. Keeps Ncol_sp near self-consistency,
            #so the final converge_Ncol_sp starts close to its goal.
            ratio0 = self.windsoln.HX/self.windsoln.atomic_masses
            start_nfs = ratio0/sum(ratio0)
            start_Ncol = np.array(self.windsoln.Ncol_sp, dtype=float)
            def Ncol_guess(nfs):
                return start_Ncol*nfs/start_nfs
            #Ramping in metallicity space 
            #Trying to jump directly to goal metallicity
            current_Z = start_Z
            step_Z = goal_Z
            self._raster_print(f'  Attempting to ramp Z from {current_Z:.1f} to {goal_Z:.1f}')
            step_mfs = self.metals.metallicity(self.windsoln.species_list,Z=goal_Z)
            ratio = step_mfs/self.windsoln.atomic_masses
            step_nfs = ratio/sum(ratio) #number fractions
            self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                                    Ncol_guess(step_nfs),
                                    self.windsoln.bcs_tuple[-1])
            self.inputs.write_physics_params(step_mfs,self.windsoln.species_list,
                                                self.windsoln.molec_adjust,
                                                kappa_opt=self.windsoln.kappa_opt,
                                                kappa_IR=self.windsoln.kappa_IR)
            if self.run_wind(expedite=True,calc_postfacto=False) != 0:
                self._normal_print("Failed to ramp directly, taking 10Z steps.")
                #Restore the current composition, so the Ncol_sp-only run below does not repeat the failed jump
                self.inputs.write_physics_params(*self.windsoln.physics_tuple)

            #If fails, ramp in smaller steps
            current_Z = self.windsoln.current_metallicity()
            step_Z = current_Z
            while abs(1-current_Z/goal_Z) > 1e-5:
                if abs(goal_Z - current_Z) >= 10:
                    if goal_Z > current_Z:
                        step_Z += 10
                    if goal_Z < current_Z:
                        step_Z -= 10
                elif abs(goal_Z - current_Z) < 10:
                    step_Z = goal_Z
                self._raster_print(f'  Attempting to ramp Z from {current_Z:.1f} to {step_Z:.1f}')
                step_mfs = self.metals.metallicity(self.windsoln.species_list,Z=step_Z)
                ratio = step_mfs/self.windsoln.atomic_masses
                step_nfs = ratio/sum(ratio) #number fractions
                self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                                     Ncol_guess(step_nfs),
                                     self.windsoln.bcs_tuple[-1])
                self.run_wind(expedite=True,calc_postfacto=False)
                
                self.inputs.write_physics_params(step_mfs,self.windsoln.species_list,
                                                 self.windsoln.molec_adjust,
                                                 kappa_opt=self.windsoln.kappa_opt,
                                                 kappa_IR=self.windsoln.kappa_IR)
                fail = 1
                delta = goal_Z - current_Z
                while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                    step_Z = current_Z + delta/(2**fail)
                    self._raster_print(f' Failed {fail}: Attempting to ramp Z from {current_Z:.1f} to {step_Z:.1f}')
                    if fail>5:
                        self._normal_print('Failed at Z = %.1f'%current_Z)
                        return 1
                        
                    step_mfs = self.metals.metallicity(self.windsoln.species_list,Z=step_Z)
                    self.inputs.write_physics_params(step_mfs,self.windsoln.species_list,
                                                     self.windsoln.molec_adjust,
                                                     kappa_opt=self.windsoln.kappa_opt,
                                                     kappa_IR=self.windsoln.kappa_IR)
                    fail+=1
                current_Z = step_Z    
            print(f'\nSuccess! Ramped to goal metallicity, Z = {current_Z:.0f} x Solar')

            if integrate_out == True:
                print("  Integrating out and attempting to converge Ncol_sp...")
                return self.converge_Rmax()
            elif (integrate_out == False) & (converge_Ncol_sp==True):
                self._normal_print("  Attempting to converge Ncol_sp...")
                self.converge_Ncol_sp(expedite=False,quiet=True)
                result = self.converge_Ys_rmin(quiet=True)
                return result
            elif converge_Ncol_sp == False:
                self._normal_print("  Note: Ncol_sp has not been converged to self-consistency.")
                return 0



#Polishing Boundary Conditions functions (many of these these enforce self-consistency, and 
#are not neccessary for precision, but are for maximal accuracy (within the inherent uncertainty 
#in the model))
    def polish_bcs(self, converge_Rmax=True, static_bcs=None, user_override_press=False,base_press=1,bolo_on=True,add_conduction=False):
        """
        Polishes upper and lower boundary conditions to self-consistency. The last step sets the base neutral fractions of species ionized at the base (converge_Ys_rmin()), since these shift when Rmax and Ncol_sp change.

        Args:
            converge_Rmax (bool, optional): If True, converges Rmax (more costly). Defaults to True.
            static_bcs (bool, optional): If True, skips running ramp_base_bcs() and maintains the current boundary conditions. Defaults to None (i.e., the value of self.static_bcs).
            user_override_press (bool, optional): If True, allows user to override pressure boundary conditions. Defaults to False.
            base_press (float, optional): Base pressure in microbars (barye) to use for boundary conditions. Defaults to 1.
            add_conduction (bool, optional): If True, adds conduction to the model if it is relevant (>0.7*heat_ion). Defaults to False as can be expensive.
        Returns:
            int: 0 if successfully polished all BCs, 5 if failed at polishing one or more BCs. See printout for more details. If "Molec. to atomic transition" has failed, plot energy_plot() to assess whether the current solution is satisfactory.
        """
        if static_bcs is None:
            static_bcs = self.static_bcs
        else:
            self.static_bcs = static_bcs
        #Checking that base bcs (Rmin, rho, T) have been converged
        #--------------
        print('Polishing up boundary conditions...')
        self.ramp_base_bcs(static_bcs=static_bcs,polish=True,base_press=base_press,user_override_press=user_override_press) 
        goal_bcs = self.find_base_bcs(user_override_press=user_override_press,base_press=base_press)
        curr_bcs = np.array(self.windsoln.bcs_tuple[:4])   
        #With bolometric heating/cooling off, the T_rmin "goal" is just the average of the current base T
        #(see ramp_base_bcs), so only Rmin and rho_rmin are checked
        check_idx = [0,2,3] if self.windsoln.bolo_heat_cool != 0 else [0,2]
        avg_diff = sum(np.array((abs(curr_bcs-goal_bcs)/goal_bcs)[check_idx]))

        #Checking that the molecular to atomic transition is occuring at the correct radius
        #--------------
        isotherm = self.converge_mol_atomic_transition(polish=True,bolo_on=bolo_on)
        width,idx = self._erf_velocity(return_idx=True,polish=True)[-2:]
        
        #Does bolometric heating/cooling impede too far into wind? 
        #If so, make it a sharper drop off
        self.windsoln.add_user_vars(expedite=True) #do postfacto calcs to get 'heat_ion' & 'boloheat'
        while len(np.where(self.windsoln.soln['heat_ion'][idx:]<self.windsoln.soln['boloheat'][idx:])[0]) > 50:
            width /= 2
            self._raster_print(f"  ...Shortening transition from molecular to atomic region. Erf width = {width:.2f} Hsc")
            if self.converge_mol_atomic_transition(polish=True,width_factor=width) != 0:
                self._normal_print(f"Attempting to shorten erfc transition region between molecular and atomic regions failed at {width:.3f}Hsc. \nCheck energy_plot() to ensure bolometric heating/cooling doesn't impede on photoionization heated region.")
                isotherm=1
                break
            idx = self._erf_velocity(return_idx=True,polish=True)[-1]
            self.windsoln.add_user_vars(expedite=True) #annoying but have to repopulate for some reason

        #If bolo heat/cooling drops off too early, it can induce an unphysical and numerically
        #unstable spike in advective cooling. This extends the range of bolo to smooth spike.
        # while any(-self.windsoln.soln['heat_advect'][100:idx+10]>
        #           self.windsoln.soln['heat_ion'][100:idx+10]):
        #     width+=1
        #     if width > 10:
        #         self._normal_print("Warning: 20 scaleheights is an unlikely width for the error function",
        #               " transitioning between molecular and atomic regions.",
        #               "\nCheck energy_plot(). Stopping here.")
        #         isotherm=1
        #         break
        #     self._raster_print(f"  ...Smoothing transition from molecular to atomic region. Erf width = {width:.2f} Hsc")
        #     isotherm = self.converge_mol_atomic_transition(polish=True,width_factor=width/2)
        #     if isotherm != 0:
        #         self._normal_print("Failed to smooth transition from molecular to atomic region."+self.clear,
        #               "Unphysical kinks in wind profile may be present at base of wind. ",
        #               "\n       Mass loss rate relatively unaffected.")
        #         isotherm=1
        #         break
        #     self.windsoln.add_user_vars(expedite=True)
        if add_conduction:
            cond_idx = len(np.where(abs(self.windsoln.soln["cool_cond"][self.windsoln.drop_index + 50:]
                        / self.windsoln.soln["heat_ion"][self.windsoln.drop_index + 50:]) > 0.7)[0])
            if cond_idx > 10:
                print("Conductive cooling is non-negligible. Adding.")
                if self.turn_on_conduction() != 0:
                    print("Failed to turn on conduction. Check energy_plot() to assess how relevant conduction will be.")

       #Converging Rmax (sets Rmax=r_cori) and/or Ncol_sp
        rcori_result = 'Success'
        if converge_Rmax==True:
            Rmax = self.converge_Rmax(final_converge_Ncol=True)
            if Rmax == 1: #occurs when relax fails
                Ncol = 0
            if Rmax==0:
                Ncol=0 
            rcori_str = f'\n   Setting Rmax to R_coriolis:         %s'
        else:
            Ncol = self.converge_Ncol_sp()
            rcori_str = ''
                    
        #Base neutral fractions last: their photoionization equilibrium shifts with Rmax and Ncol_sp
        Ys = self.converge_Ys_rmin(quiet=True)

        warn = ''
        bc_result = 'Success'
        iso_result = 'Success'
        ncol_result = 'Success'
        ys_result = 'Success'
        warn2=f'''-\nPolishing boundary conditions:\n   Base boundary conditions:           %s\n   Molec. to atomic transition:        %s\n   Self-consist. Ncol at sonic point:  %s'''+rcori_str+'''\n   Base neutral fractions (Ys_rmin):   %s'''
        fails = 0
        if avg_diff > 1e-2:
            fails += 1
            warn += ' base boundary conditions (ramp_base_bcs),'
            bc_result = 'Held const.' if static_bcs else 'Failed' #label always matches the fail count
        if isotherm == 1 or (self.windsoln.bolo_heat_cool > 0.0 and self.windsoln.bolo_heat_cool < 1.0):
            fails += 1
            warn += ' bolometric heating/cooling & molecular layer (converge_mol_atomic_transition),'
            iso_result = 'Failed'
        if Ncol != 0:
            fails += 1
            warn += ' Ncol at sonic point (converge_Ncol_sp),'
            ncol_result = 'Failed'
        try:
            if Rmax != 0:
                fails += 1
                warn += ' setting Rmax to R_coriolis (converge_Rmax)'
                rcori_result = 'Failed'
        except NameError:
            warn += ''
        if Ys not in (0, 4):
            fails += 1
            warn += ' base neutral fractions (converge_Ys_rmin)'
            ys_result = 'Failed'
            
       
        if (len(warn)>0) and (warn[-1] == ','):
            warn = warn[:-1]
        
        if fails == 0:
            #enforces outward integration
            self.integrate_out(quiet=True)
            self._normal_print("  All boundary conditions succesfully polished to self-consistency.")
            return 0
        else:
            if converge_Rmax == True:
                self._normal_print(warn2 %(bc_result,iso_result,ncol_result,rcori_result,ys_result))
            else:
                self._normal_print(warn2 %(bc_result,iso_result,ncol_result,ys_result))
            return 5
        

        
    def converge_mol_atomic_transition(self,width_factor=0.,_called_in_ramp_bcs=False,polish=False, bolo_on=True):
        """
        _Formerly run_isotherm()_
        
        Ramps the complementary error function that governs the transition from the molecular to atomic regions in the atmosphere. The mean molecular weight transition is controlled by sim.windsoln.molec_layer; bolometric heating/cooling uses the same erfc location but is scaled by sim.windsoln.bolo_heat_cool independently.

        If both bolometric heating/cooling (bolo_heat_cool) and the molecular weight transition (molec_layer) are off (== 0.0), this function returns immediately. Setting molec_layer=0 turns off the mu erfc while leaving bolo_heat_cool unaffected, and vice versa.

        Criterion for transition: when photoionization heating begins to dominate over the PdV cooling and a wind will launch.
        Below the wind, for an average planet, molecules have not photodissociated so mu should be mean molecular weight instead of mean atomic weight and the erf enforces this. Molecular opacities mean that bolometric heating and cooling dominate the energy budget and create an isotherm in the molecular region below the wind. In the optically thin atomic wind, bolometric heating and cooling are negligible, so the erf also enforces the drop off of bolometric heating and cooling.

        If a user needs to call this function for some reason, width_factor is the only argument they should need to change. For numerical or physical reasons it may be necessary for the transition to occur over more than 1 scaleheight. In this case, increase width_factor.

        Args:
            width_factor (float, optional): Factor to adjust the width in scaleheights of the transition region. Defaults to 0.
            _called_in_ramp_bcs (bool, optional): Set True if called within ramp_base_bcs to avoid recursion issues. Defaults to False.
            polish (bool, optional): If True, computes full postfacto heat_ion & cool_PdV for more accurate transition point. Defaults to False.
            bolo_on (bool, optional): If polish=True, bolo_on=True turns on bolometric heating/cooling if appropriate. Defaults to True.

        Returns:
            int or tuple: Index of transition if return_idx is True, otherwise status code.
        """
        #if both molecular layer and bolo heating/cooling are off, nothing to converge
        if (self.windsoln.bolo_heat_cool == 0.0) and (self.windsoln.molec_layer == 0.0) and (polish==False):
            return 0
        #if we have stipulated it should be skipped
        if (polish==False) and (self.skip==True):
            return 0
        
        #loading last working solution to do this
        self.load_planet(self.wpath+'saves/windsoln.csv',calc_postfacto=False,
                         print_atmo=False,print_warnings=False)
    
        
        #if there is an unphysical spike in heat_advect at base of wind, widen erfc
        #to-do: probably should just do this in polish, not every time since costly
        if polish:
            #generate the goal erfc parameters
            v_drop,rate,width,idx = self._erf_velocity(_called_in_ramp_bcs=_called_in_ramp_bcs,
                                                        polish=polish,
                                                        width_factor=width_factor,
                                                        return_idx=True) 
            self.windsoln.add_user_vars(expedite=True)
            while any(-self.windsoln.soln['heat_advect'][100:idx+10]>
                    self.windsoln.soln['heat_ion'][100:idx+10]):
                width+=1
                if width > 10:
                    self._normal_print("Warning: 20 scaleheights is an unlikely width for the error function transitioning between molecular and atomic regions. \nCheck energy_plot(). Stopping here.")
                    #reset to last working solution
                    self.load_planet(self.wpath+'saves/windsoln.csv',calc_postfacto=False,
                                    print_atmo=False,print_warnings=False)
                    break
                self._raster_print(f"  ...Smoothing transition from molecular to atomic region to prevent numerical instabilities. Trying erf width = {width:.2f} Hsc")
                v_drop,rate = self._erf_velocity(width_factor=width,_called_in_ramp_bcs=_called_in_ramp_bcs,polish=polish)
                #for now, keep current radial erfc drop off location and just change width
                isotherm = self.ramp_molecular_erfc(v_drop=self.windsoln.erf_drop[0], rate=rate, polish=polish)
                if isotherm != 0:
                    # if polish == True:
                    self._normal_print("Failed to smooth transition from molecular to atomic region. Unphysical kinks in wind profile may be present at base of wind. \n       Mass loss rate relatively unaffected.")
                    self.load_planet(self.wpath+'saves/windsoln.csv',calc_postfacto=False,
                                    print_atmo=False,print_warnings=False)
                    break
                self.windsoln.add_user_vars(expedite=True)    
        
        # Now ramp the erfc to the goal values as usual
        v_drop,rate,width,idx = self._erf_velocity(_called_in_ramp_bcs=_called_in_ramp_bcs,
                                polish=polish,
                                width_factor=width_factor,
                                return_idx=True) 
        result = self.ramp_molecular_erfc(v_drop, rate, polish=polish) 
        if result != 0:
            return 1            

        #on final polishing run, check if bolometric heating/
        #cooling should be added back in
        if polish:
            self.windsoln.add_user_vars(expedite=True)
            heat = self.windsoln.soln['heat_ion']
            cool = self.windsoln.soln['cool_PdV']
#                 heat,cool = self.quick_calc_heat_cool()
            if len(np.where(-cool[:20]<heat[:20])[0]) > 3:
                out_str = f"  NOTE: Photoionization heating dominates down to base of sim ({self.windsoln.Rmin:.3f} Rp).\n       | Molecular layer still turned off. Max error in dM/dt ~ 10%. \n       | See documentation for workaround."
                if _called_in_ramp_bcs == False:
                    self._normal_print(out_str)
                return 0
            
            if (self.windsoln.bolo_heat_cool == 0):
                result_on = self.turn_on_molecular_layer(_called_in_polish=polish)
                return result_on
            else:
                return 0
        else:
            return 0
        
    def ramp_molecular_erfc(self,v_drop,rate,polish=False):
        '''Ramps the molecular-to-atomic transition complementary error function to the desired radial drop off location and rate. These values can be obtained from sim._erf_velocity().

        Should rarely need to be run by user. Manually changing the erfc parameters is only necessary if sim.converge_mol_atomic_transition() fails to converge the erfc parameters automatically.

        Args:
            v_drop (float): Velocity at the radial location of the erfc drop in units of cm/s
            rate (float): Rate of the erfc drop off

        Returns:
            int: Status code. 0 for success, 1 for failure.
        '''
        diffs = np.array([abs(v_drop-self.windsoln.erf_drop[0])/v_drop,
                         abs(rate-self.windsoln.erf_drop[1])/rate])
        if any(diffs) > 1e-5:
            current_erfs =  np.array([self.windsoln.erf_drop[0],self.windsoln.erf_drop[1]])
            goal_erfs    = np.array([v_drop,rate])
            try_smoothing = True
            fail = 0
            smaller_delta=np.array([0,0])
            # if (self.windsoln.bolo_heat_cool == 1):
            if (self.skip == False) or (polish == True):
                while np.mean(abs(goal_erfs - current_erfs)/goal_erfs) > 1e-5:
                    self._raster_print(f"   ...Ramping molecular-to-atomic transition erfc: Current {current_erfs[0]:.3e}, {current_erfs[1]:.3e}. Goal {goal_erfs[0]:.3e}, {goal_erfs[1]:.3e}.")
                    delta = goal_erfs - current_erfs
                    if fail > 0: #take smaller stepsizes to goal
                        if abs(sum(delta)) < abs(sum(smaller_delta)):
                            smaller_delta = delta
                        self._raster_print(f"   ...Proceeding with smaller stepsizes: Current {current_erfs[0]:.3e}, {current_erfs[1]:.3e}. Trying: {current_erfs[0]+smaller_delta[0]:.3e}, {current_erfs[1]+smaller_delta[1]:.3e}. Goal {goal_erfs[0]:.3e}, {goal_erfs[1]:.3e}.")
                        self.inputs.write_bcs(*self.windsoln.bcs_tuple[:6],
                                                current_erfs+smaller_delta)
                    else:
                        self._raster_print(f"   ...Trying: {current_erfs[0]+delta[0]:.3e}, {current_erfs[1]+delta[1]:.3e}. Current {current_erfs[0]:.3e}, {current_erfs[1]:.3e}. Goal {goal_erfs[0]:.3e}, {goal_erfs[1]:.3e}.")
                        self.inputs.write_bcs(*self.windsoln.bcs_tuple[:6],
                                                current_erfs+delta)
                    
                    fail = 0
                    while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                        fail += 1
                        limit = 10
                        if self.windsoln.nspecies > 5:
                            limit = 4
                        if fail >= limit:
                            current_erfs = self.windsoln.erf_drop
                            self._normal_print(f"  Too many attempts to ramp error function. Skipping subsequent attempts until polishing. Goal: {goal_erfs[0]:.3e}, {goal_erfs[1]:.3e}. Current: {current_erfs[0]:.3e}, {current_erfs[1]:.3e}.")
                            self.skip = True
                            return 1
                        elif (fail <= 2) & (try_smoothing==True): #try smoothing out erf
                            step_erfs = np.copy(current_erfs)
                            step_erfs[1] *= 5*fail
                            self.inputs.write_bcs(*self.windsoln.bcs_tuple[:6],
                                                    step_erfs)
                            self._raster_print(f"  Erfc Fail {fail:d}: Smoothing transition: {step_erfs[1]}")
                            if fail == 2:
                                try_smoothing=False #if this doesn't work, don't keep trying

                        elif (fail<limit) : #try taking a smaller step
                            smaller_delta = delta/(fail+1)
                            self._raster_print(f"   ..Fail {fail}: Current {current_erfs[0]:.3e}, {current_erfs[1]:.3e}. Trying {current_erfs[0]+smaller_delta[0]:.3e}, {current_erfs[1]+smaller_delta[1]:.3e}. Goal {goal_erfs[0]:.3e}, {goal_erfs[1]:.3e}."+self.clear)
                            step_erfs = current_erfs+smaller_delta
                            # self._raster_print(f" Erfc Fail {fail:d}: goal {goal_erfs[0]:.3e} {goal_erfs[1]:.3e}, step {step_erfs[0]:.3e} {step_erfs[1]:.3e}")
                            self.inputs.write_bcs(*self.windsoln.bcs_tuple[:6],
                                                    step_erfs)
                    current_erfs = self.windsoln.erf_drop
                # self._raster_print(f"  Successfully ramped molecular-to-atomic transition erfc to {self.windsoln.erf_drop[0]:.3e}, {self.windsoln.erf_drop[1]:.3e}."+self.clear)
                return 0
            else:
                # self._raster_print(f"  Skipping ramping of molecular-to-atomic transition erfc until polishing.")
                # self.skip = True
                return 1

        
    def ramp_base_bcs(self,user_Rmin=None,user_rho_Rmin=None,user_T_Rmin=None,base_press=1,user_override_press=False,static_bcs=None,
                      Kappa_opt=None,Kappa_IR=None,molec_adjust=None,
                      adiabat=False, polish=False,
                      intermediate=False, tolerance=0.1):
        """
        Ramps Rmin, mass density at Rmin (rho_Rmin), and temperature at Rmin (T_Rmin) to the physical values computed in base_bcs().
        There are two main paths: Setting the base pressure (wherein the BCs are set automatically) or specifying Rmin, rho_Rmin, and T_Rmin directly.
        Default is the values at base_press = 1 microbar. If the loaded solution base BC is at higher pressure, base_press will stay that value in subsequent iterations.

        Args:
            user_Rmin, user_rho_Rmin, user_T_Rmin (float or None, optional): If user wants to directly specify Rmin (Rp), rho_Rmin (g/cm^3), or T_rmin (K), set these to the desired values. Defaults to None, in which case these values will be computed by find_base_bcs(base_press) and ramped to.
            base_press (int or float, optional): Desired pressure at base of simulation in microbars. Defaults to 1. Default will be overridden if loaded solution has different base press, unless user_override_press=True.
            user_override_press (bool, optional): To lower or raise pressure of base, set True. Defaults to False.
            static_bcs (bool, optional): If True, skips running ramp_base_bcs() and maintains the current boundary conditions. Defaults to None (i.e., the value of self.static_bcs).
            Kappa_opt (float or None, optional): Optical opacity in the molecular layer below wind. Defaults to self.windsoln.kappa_opt if None (typically, 4e-3).
            Kappa_IR (float or None, optional): IR opacity in the molecular layer below wind. Defaults to self.windsoln.kappa_IR if None (typically, 1e-2).
            molec_adjust (float, optional): Dimensionless mean molecular weight. Mu of H2 is 2.3*mH. Defaults to current self.windsoln.molec_adjust if None. If self.windsoln.molec_layer = 0, molec_adjust has no effect.
            adiabat (bool, optional): If True, computes base BCs assuming atmosphere is adiabatic below wind. Defaults to False.
            polish (bool, optional): If True, skips ramping T when self.windsoln.bolo_heat_cool=0 to avoid costly iteration. Defaults to False.
            intermediate (bool, optional): If True, returns early if average difference is below tolerance. Defaults to False.
            tolerance (float, optional): Tolerance for intermediate ramping. Defaults to 0.1.

        Returns:
            int: 0 if successfully ramped base boundary conditions, 1 if failed.
        """
        if Kappa_opt is None:
            Kappa_opt = self.windsoln.kappa_opt
        if Kappa_IR is None:
            Kappa_IR = self.windsoln.kappa_IR
        if static_bcs is None:
            static_bcs = self.static_bcs
        else:
            self.static_bcs = static_bcs
        if static_bcs==True:
            return
        rho_scale = self.windsoln.scales_dict['rho']
        T_scale = self.windsoln.scales_dict['T']
        #Unless user wants to override the base pressure, take the pressure to be the base pressure saved to solution
        if user_override_press == False:
            P = self.windsoln.soln['rho'][0]*const.kB*self.windsoln.soln['T'][0]/(self.windsoln.calc_mu()[0])
            rounded_base = np.round(P/10)*10
            if rounded_base < 1:
                rounded_base = 1
            if rounded_base != base_press:
                base_press = rounded_base #=P would prob be more accurate in case someone sets it to 2
        
        if molec_adjust is not None:
            self._raster_print(f"  Setting molec_adjust to {molec_adjust:.2f}")
            self.ramp_molec_adjust(molec_adjust)
        else:
            molec_adjust = self.windsoln.molec_adjust

        goal_bcs = self.find_base_bcs(None,
                                 Kappa_opt,Kappa_IR,adiabat,base_press,
                                 user_override_press)
        goal_bcs = np.array(goal_bcs)
        if user_Rmin is not None:
            goal_bcs[0] = user_Rmin
        if user_rho_Rmin is not None:
            goal_bcs[2] = user_rho_Rmin/rho_scale

        #invoke averaging scheme to prevent unphysical/numerically unstable oscillations if bolo_heat_cool is off. Overridden by user input T.
        if self.windsoln.bolo_heat_cool == 0: #an approximation
            goal_bcs[3] = np.average(self.windsoln.soln['T'][:10])/self.windsoln.scales_dict['T'] 
        if user_T_Rmin is not None:
            goal_bcs[3] = user_T_Rmin/T_scale

        curr_bcs = np.array(self.windsoln.bcs_tuple[:4])        
        avg_diff = np.array((abs(curr_bcs-goal_bcs)/goal_bcs)[[0,2,3]])
        if (intermediate==True) and all(avg_diff < tolerance):
            return
        
        if sum(abs((goal_bcs - curr_bcs)/goal_bcs)[[0,2,3]]) > 1e-2:
            self._raster_print(f"  Attempting to ramp Rmin:{curr_bcs[0]:.2f}->{goal_bcs[0]:.2f}Rp, rho:{curr_bcs[2]*rho_scale:.3e}->{goal_bcs[2]*rho_scale:.3e}g/cm3, T:{curr_bcs[3]*T_scale:.0f}->{goal_bcs[3]*T_scale:.0f}K")
            self.inputs.write_bcs(*goal_bcs,*self.windsoln.bcs_tuple[4:])

            if self.run_wind(expedite=True,calc_postfacto=False) == 1: 
                self._raster_print(f"\n  ..Initial jump failed. Ramping variables individually."+self.clear)
                if abs((self.windsoln.Rmin - goal_bcs[0])/goal_bcs[0]) > 4e-3:
                    self.ramp_Rmin(goal_bcs[0],_called_in_polish=True)
                if abs((self.windsoln.T_rmin  - goal_bcs[3])/goal_bcs[3]) > 9e-2:
                    # if (polish == True) & (self.windsoln.bolo_heat_cool==0):
                    #     print(f"   Skipping ramping T to avoid costly iterations. Current: {self.windsoln.T_rmin*T_scale:.0f}K. Estimated goal: {goal_bcs[3]*T_scale:.0f}K")
                    # else:
                    self.ramp_T_rmin(goal_bcs[3],_called_in_polish=True)
                if abs((self.windsoln.rho_rmin -  goal_bcs[2])/goal_bcs[2]) > 1e-4:
                    self.ramp_rho_rmin(goal_bcs[2],_called_in_polish=True)

        curr_bcs = np.array(self.windsoln.bcs_tuple[0:4])
        if sum(abs((goal_bcs - curr_bcs)/goal_bcs)[[0,2,3]]) > tolerance*1.01: 
            if (polish == True) & (self.windsoln.bolo_heat_cool==0):
                self._raster_print("  Successfully ramped base boundary conditions.")          
                return 0
            else:
                self._raster_print("  Failed to ramp bcs. This can occur when attempting to set base at too high or too low of pressure (e.g., for very high or very low gravity planets).")
                self._normal_print(f"  Rmin: Current {curr_bcs[0]:.2f}, Goal {goal_bcs[0]:.2f}Rp; Rho: Curr {curr_bcs[2]*rho_scale:.3e}, Goal {goal_bcs[2]*rho_scale:.3e}g/cm3; T: Curr {curr_bcs[3]*T_scale:.0f}, Goal {goal_bcs[3]*T_scale:.0f}K")
                return 1
        else:
            self._raster_print("  Successfully ramped base boundary conditions.")          
            return 0

    
    
    def find_base_bcs(self,molec_adjust=None,Kappa_opt=None,
                 Kappa_IR=None,adiabat=False,
                 base_press=1,user_override_press=False): 
        """
        Sets base of simulation below XUV tau=1 surface and assumes bolometric heating & cooling of molecules dominates there.

        Computes the density and temperature at either R_ubar (microbar pressure radius) or R_IR (vertical tau=1 surface to IR radiation). Between this radius and the nanobar radius where wind is launched, the temperature profile is an isotherm at the skin temperature. If R_IR is below Rp, it takes R_mbar to be the base of the simulation.

        Assumes that Rp is the slant path optical tau = 1 surface. Computes skin temperature by balancing bolometric heating and cooling. Computes effective temperature from stellar bolometric luminosity. For highly irradiated planets (most planets for which atmospheric escape is significant), it is an isotherm at T_eff=L_star/(16*pi*sigma_sb*a^2) between R_IR and Rp or an isotherm at T_skin between R_mbar and Rp. If adiabat=True, computes the R_IR assuming an adiabat between T_eff and T_skin.

        For high metallicity atmospheres, users should increase the molecular adjustment factor (molec_adjust). Likewise, they should change Kappa_opt and Kappa_IR.

        Args:
            molec_adjust (float, optional): Dimensionless mean molecular weight. Mu of H2 is 2.3*mH. Defaults to self.windsoln.molec_adjust if None. If molec_adjust == 0, turns off molecular layer.
            Kappa_opt (float or None, optional): Optical opacity. Defaults to self.windsoln.kappa_opt if None (4e-3).
            Kappa_IR (float or None, optional): IR opacity. Defaults to self.windsoln.kappa_IR if None (1e-2).
            adiabat (bool, optional): If True, computes IR BCs assuming an adiabat. Defaults to False.
            base_press (int or float, optional): Pressure at base of simulation in microbars. Defaults to 1.
            user_override_press (bool, optional): If True, overrides base pressure. Defaults to False.

        Returns:
            tuple: (R, Rmax, rho, T)
                R (float): Radius at base of simulation in units of Rp
                Rmax (float): Set by original boundary conditions, units of Rp
                rho (float): Density in units of RHO0 from defs.h (1e-15 ~nBAR*MH/K/T0)
                T (float): Effective temperature in units of T0 (1e4 K)
        If R_IR > Rp:
            Returns: R_IR, Rmax, rho_IR, T_eff
        Else:
            Returns: Rp, Rmax, rho_Rp, T_skin
        """
        if Kappa_opt is None:
            Kappa_opt = self.windsoln.kappa_opt
        if Kappa_IR is None:
            Kappa_IR = self.windsoln.kappa_IR
#         #computing current pressure at base. If current base pressure > 1, set current as base pressure
#         #this is because some high flux planets may need lower lower BC to capture all heating
        rho_scale = self.windsoln.scales_dict['rho']
        T_scale = self.windsoln.scales_dict['T']
        # mu = self.windsoln.calc_mu()[0]
        if (molec_adjust is None):
            molec_adjust = self.windsoln.molec_adjust
            mu = self.windsoln.calc_mu()[0]
        else:
            mu = molec_adjust*const.mH
        if user_override_press == False:
            P = self.windsoln.soln['rho'][0]*const.kB*self.windsoln.soln['T'][0]/mu
            rounded_base = np.round(P/10)*10
            if rounded_base < 1:
                rounded_base = 1
            if rounded_base != base_press:
                base_press = rounded_base #=P would prob be more accurate in case someone sets it to 2
        
        Rp = self.windsoln.Rp
        # if 0 < molec_adjust <= 1:
        #     self._normal_print("WARNING: Molecular adjustment factor should be >1 to account for increased mean weight due to molecules, instead of atoms, lower in atmosphere (below the wind).")
        F_opt = self.windsoln.Lstar/(4*np.pi*self.windsoln.semimajor**2)
        T_skin = (F_opt*(Kappa_opt+Kappa_IR/4)/(2*const.sig_SB*Kappa_IR))**0.25
        T_eff = (F_opt/(4*const.sig_SB))**0.25
        #rho_Rp derived from optical slant path tau=1 geometry
        rho_Rp = np.sqrt(mu*const.G*self.windsoln.Mp / (8 * Rp**3 *const.kB*T_skin)) / Kappa_opt
        P_Rp = rho_Rp*const.kB*T_skin / mu #in barye = 1e-6 bar

        #take solution base as base_press to ease computational burden of going down to Rp
        cs2 = (const.kB*T_skin/mu)
        R_mbar = (((cs2/(const.G*self.windsoln.Mp))* np.log(base_press/P_Rp) 
                   + 1/self.windsoln.Rp )**(-1))
        rho_mbar = base_press * mu / (const.kB*T_skin)

        if adiabat == True:
            G = const.G
            kB = const.kB
            denom = (7/2)*(kB*T_eff/mu) * ( 1 - (2*Kappa_opt/Kappa_IR + 1/2)**0.25 ) + G*self.windsoln.Mp/Rp
            R_IR = G*seljjuf.windsoln.Mp / denom
            Kappa_term =  (2*Kappa_opt/Kappa_IR+1/2)**(-6/8)/Kappa_opt
            rho_IR = np.sqrt( mu*G*self.windsoln.Mp / (8*Rp**3 * kB*T_eff) ) * Kappa_term
        else:
            Hsc = const.kB*T_eff*(Rp**2) /(mu*const.G*self.windsoln.Mp) #scaleheight at Rp (approximately Hsc at R_IR)
            rho_IR = 1/(Kappa_IR*Hsc)
            # R_IR = rho_Rp*np.exp(-Rp/Hsc)
            if Rp/Hsc > 690:
                R_IR = 0
            else:
                R_IR = Rp**2 /( Hsc * np.log(rho_IR/rho_Rp*np.exp(Rp/Hsc)) )
        if R_IR > Rp:
            self._normal_print('Using vertical tau=1 for IR photons, R_IR.')
            return R_IR/Rp,self.windsoln.Rmax,rho_IR/rho_scale,T_eff/T_scale
        else:
            if self.windsoln.bolo_heat_cool == 0: #an approximation
                T_skin = np.average(self.windsoln.soln['T'][:10])

            return R_mbar/Rp,self.windsoln.Rmax,rho_mbar/rho_scale,T_skin/T_scale

        
        
    def converge_Rmax(self,final_converge_Ncol=True):
        """
        Self-consistently sets Rmax to be the Coriolis length. Does not worry about converging other boundaries. Cannot be expedited as the Coriolis length must be calculated.

        Args:
            final_converge_Ncol (bool, optional): If True, converges Ncol_sp self-consistently again after Rmax has been set to Rcori. Defaults to True.

        Returns:
            int: Status code. 0 for success, other values for failure modes.
        """
        # try: # Check if r_cori has be calculated
        #     self.windsoln.R_cori
        if np.isnan(self.windsoln.R_cori):
            if self.windsoln.integrate_outward == 0:
                self.inputs.write_flags(*self.windsoln.flags_tuple,
                                        integrate_out=True)
                out = self.run_wind(calc_postfacto=False)
                attempt = 0
                while out == 4:
                    attempt += 1
                    self.windsoln.bcs_tuple[-2] = self.windsoln.Ncol_sp*10*attempt
                    self._raster_print(f"  ..Raising Ncol to allow outward integration. Attempt {attempt:d}.")
                    self.inputs.write_bcs(*self.windsoln.bcs_tuple)
                    if attempt > 6:
                        self._normal_print("Failed to integrate outwards even after raising Ncol. Suspicious.")
                        self.converge_Ncol_sp()
                        self.converge_Ys_rmin(quiet=True)
                        return 1
                    out = self.run_wind(calc_postfacto=False)
                else:
                    if out == 1:
                        self._normal_print("Relaxation error.")
                        return 1
                    elif out == 0:
                        self._raster_print("Successfully integrated outwards. Now converging Rmax...")
                        self.windsoln.calc_Coriolis()
            else:
                self.windsoln.calc_Coriolis()

        if np.isnan(self.windsoln.R_cori):
            self._normal_print("Coriolis length is NaN. This can occur when no real sonic point has been found.\n    Check that sim.windsoln.soln['v'] and sim.windsoln.soln['cs'] intersect. \n    Rmax will not be converged.")
            return 1
        # First while statement extends domain far past true Coriolis length
        while (self.windsoln.Rmax < self.windsoln.R_cori):
            self._raster_print("  ..Rmax {:.4e}, r_Cori {:.4e}"
                  .format(self.windsoln.Rmax, self.windsoln.R_cori))
            bcs_tuple = self.windsoln.bcs_tuple
            # Just go far enough to ensure true R_cori is within domain
            bcs_tuple[1] = min(self.windsoln.R_cori+10,
                               1.5*self.windsoln.R_cori)
            self.inputs.write_bcs(*bcs_tuple)
            failed = 0
            if self.run_wind(calc_postfacto=False) != 0:
                self._normal_print("\nERROR: Failed to integrate outwards to r_Cori: {:.3e} "
                      "reverting back to {:.3e}."
                      .format(self.windsoln.R_cori, self.windsoln.Rmax))
                bcs_tuple[1] = self.windsoln.Rmax
                self.inputs.write_bcs(*bcs_tuple)
                return 1
            self.windsoln.calc_Coriolis()
            
        # Second while statement whittles down to true Coriolis length
        while (abs(1.-self.windsoln.Rmax/self.windsoln.R_cori) > 1e-2):
            self._raster_print("  ..Rmax {:.4e}, r_Cori {:.4e}"
                  .format(self.windsoln.Rmax, self.windsoln.R_cori))
            delta_Rmax = self.windsoln.Rmax-self.windsoln.R_cori
            bcs_tuple = self.windsoln.bcs_tuple
            bcs_tuple[1] = self.windsoln.Rmax-0.99*delta_Rmax
            self.inputs.write_bcs(*bcs_tuple)
            failed = self.run_wind(calc_postfacto=False)
            if failed:
                self._normal_print('\nERROR: Failed to even get relax code to run')
                return 1
            self.windsoln.calc_Coriolis()
        ys_result = 0
        if final_converge_Ncol == True:
            ncol = self.converge_Ncol_sp(expedite=False,integrate_out=True)
            ys_result = self.converge_Ys_rmin(quiet=True)
            if ys_result not in (0, 4):
                #Rmax and Ncol_sp are still converged, so finish integrating out below before returning
                self._normal_print(f"Converged Rmax to {self.windsoln.Rmax:.6f}, but failed to converge base neutral fractions (converge_Ys_rmin returned {ys_result}).")
            elif ncol == 0:
                self._normal_print(f"Successfully converged Rmax to {self.windsoln.Rmax:.6f} (Ncol also converged).")
            elif ncol == 3:
                self._normal_print(f"Successfully converged Rmax to {self.windsoln.Rmax:.6f} (To preserve outward integration, Ncol was slightly increased => Mdot error < ~10%).")
            else:
                self._normal_print(f"Converged Rmax to {self.windsoln.Rmax:.6f}, but failed to converge Ncol_sp (converge_Ncol_sp returned {ncol}).")
        else:
            self._normal_print(f"Successfully converged Rmax to {self.windsoln.Rmax:.6f}. It is recommended to run converge_Ncol_sp(integrate_out=True) as Ncol will have updated.")
        self.windsoln.add_user_vars()
        # self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=True)
        self.integrate_out(quiet=True)
        return ys_result if ys_result not in (0, 4) else 0
    

    def converge_Ncol_sp(self,expedite=False,integrate_out=False,quiet=False):
        """
        Description:
            Self-consistently converges Ncol at the sonic point, such that the 
            column density boundary condition for each species, Ncol_sp,
            matches the number density at the sonic point.

        Args:
            expedite - bool; default = False. True speeds solutions by not integrating
                                              past Sonic Point.
            integrate_out - bool; default = False. Forces outward integration by raising Ncol_sp
                                                   incrementally. Final Ncol_sp may be slightly higher 
                                                   than self-consistent.
            quiet - bool; default = False. Prints warnings about Ncol_sp being only estimates if
                                            integrate_out = False.
        Returns:
            int: 0 success; 1 relaxation failure; 2 failed to step to goal Ncol_sp; 3 integrated out
                 with Ncol_sp raised above goal; 4 outward integration still failing after raising Ncol_sp.
        """
        scale = self.windsoln.scales_dict['Ncol_HI'] #scales the same across species
        #self-consistent Ncol finder
        Ncol_current,Ncol_goal = self.find_self_consistent_Ncol(warning=False)
        Ncol_goal[Ncol_goal==0] = 1e-10*Ncol_goal[0]
        Ncol_current = np.copy(self.windsoln.Ncol_sp)
        
        if expedite == True:
            self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=False)
        else:
            self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=True)
                
            
        #needs large convergence condition, otherwise will iterate indefinitely
        niter = 0 #a check
        while np.mean(np.abs((Ncol_goal-Ncol_current)/Ncol_goal)) > 0.08: #mean |rel. diff| so species can't cancel
            niter += 1
            if niter > 10:
                self._normal_print(f'Too many iterations (current average diff {avg:.2e}).')
                return 1
            avg = np.mean(np.abs((Ncol_goal-Ncol_current)/Ncol_goal))
            self._raster_print(f'  ...Ramping Ncol Iter {niter:d}: Current average diff {avg:.2e}')            
            self.windsoln.bcs_tuple[5][:] = Ncol_goal  
            self.inputs.write_bcs(*self.windsoln.bcs_tuple)
            fail = 1
            result = self.run_wind(expedite=expedite,calc_postfacto=False)
                    
            while result != 0:
                attempt = 0
                if result == 4:
                    if integrate_out == False:
                        self._raster_print(" ...Integration error. Turning off outward integration.")
                        self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=False)
                        result = self.run_wind(expedite=expedite,calc_postfacto=False) 
                    else:
                        self._raster_print("  ...Integration error. To preserve outward integration, raising Ncol_sp slightly and returning.")
                        self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=True)
                        self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                                             Ncol_goal*1.1,
                                             self.windsoln.bcs_tuple[-1])
                        fail = 0 
                        result = self.run_wind(expedite=False,calc_postfacto=False)
                        while (result==4) and (fail < 10):
                            fail+=1
                            self._raster_print(f"  ...Attempting to integrate out. Ncol_sp x{(1+(fail+1)/10):.1f}")
                            self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                                                  Ncol_goal*(1+(fail+1)/10),
                                                  self.windsoln.bcs_tuple[-1])
                            result = self.run_wind(expedite=False,calc_postfacto=False)
                        if result == 0:
                            if fail == 0:
                                return 0  
                            if fail > 0:
                                self._raster_print(f"  Successfully integrated out w/ Ncol_sp = {(1+(fail+1)/10):.1f} x goal Ncol_sp. Error in Mdot < ~10%.\n")
                                return 3
                        else:
                            self._normal_print("  Failed to integrate outward after raising Ncol_sp.")
                            return 4 if result == 4 else 1
                else:
                    delta = (Ncol_goal - Ncol_current)/(2*fail)
                    Ncol_step = Ncol_current + delta
                    self.windsoln.bcs_tuple[5][:] = Ncol_step 
                    self.inputs.write_bcs(*self.windsoln.bcs_tuple)
                    self._raster_print(f'  ...Fail {fail:d}: Attempting Ncol_sp = {Ncol_step*scale}.')

                    if fail > 10:
                        self._normal_print(f"\nFailed at Ncol_sp = {Ncol_current} & Goal = {Ncol_goal}.") #summed neutral number density
                        return 2
                    result = self.run_wind(expedite=expedite,calc_postfacto=False)
                    fail += 1
            
            Ncol_current,Ncol_goal = self.find_self_consistent_Ncol(warning=False) 
            Ncol_current = np.copy(self.windsoln.Ncol_sp)

        Ncol_current,Ncol_goal = self.find_self_consistent_Ncol(warning=False) 
        avg = np.mean(np.abs((Ncol_goal-Ncol_current)/Ncol_goal))
        if quiet == False:
            self._raster_print(f' Success! Average Ncol difference: {avg:.2e}')

        #Final convergence of all species at once (MAY NOT WANT THIS BECAUSE WILL MOVE GOAL again)
        if niter != 0:
            if expedite == True:
                if quiet == False:
                    self._raster_print('  ...Attempting Final Ncol Convergence. (Note: This is an estimate. Cannot converge precisely without outward integration).')  
                    integrate_out=0
            if expedite == False:
                if quiet == False:
                    self._raster_print('  ...Attempting Final Ncol Convergence.')  

            self.windsoln.bcs_tuple[5][:] = Ncol_goal
            self.inputs.write_bcs(*self.windsoln.bcs_tuple)
            self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=integrate_out)
            result = self.run_wind(expedite=expedite,calc_postfacto=False)
            if result == 4:
                if quiet == False:
                    self._normal_print(f'Failure at last Ncol convergence. Last working solution should be fine for most purposes. Average diff from self-consistent value: {avg:.2e}')
                return 4
            elif result == 1:
                self._normal_print('Failure at the endgame.')
                return 1            
        return 0

    
    
    def find_self_consistent_Ncol(self,method=1,warning=True):
        """
        Computes the self-consistent column density sonic point boundary condition from the neutral number density of a given species.

        Args:
            method (int, optional): Method for calculation. Defaults to 1.
            warning (bool, optional): If True, prints warnings. Defaults to True.

        Returns:
            tuple: (currents, goals)
                currents (np.ndarray): Array of current Ncol_sp values.
                goals (np.ndarray): Array of self-consistent Ncol_sp values.
        """
        #sonic_index = index of sonic point radius
        scale = self.windsoln.scales_dict['Ncol_HI'] #scales the same across species
        goals = np.zeros(self.windsoln.nspecies)
        currents = np.zeros(self.windsoln.nspecies)
        # R_sp = Rmin + z can round to just past the last grid point when the domain ends at the
        # sonic point (no outward integration), so clip to the last index
        # The 1e-9 offset stops the same rounding from skipping the sonic point itself, which would drop
        # the first (wide) outward cell from the integral below
        sonic_index = min(np.searchsorted(self.windsoln.soln_norm['r'], self.windsoln.R_sp-1e-9),
                          len(self.windsoln.soln_norm['r'])-1)
        r_cm = self.windsoln.soln['r'].to_numpy()
        for j,sp_name in enumerate(self.windsoln.species_list):
            sp_name = sp_name.replace(' ','')
            # Cascade-aware neutral density: for a chain child (e.g. CII with
            # parent CI) the absorbing sub-pool is (1-Ys_parent)*(HX_parent/m_parent)*rho,
            # and the absorbing (lower) fraction within that pool is Ys_child.
            p = self.windsoln.chain_parent[j]
            if p >= 0:
                sp_p = self.windsoln.species_list_unspaced[p]
                eff_ntot = ((1.0 - self.windsoln.soln['Ys_'+sp_p])
                            * self.windsoln.HX[p] / self.windsoln.atomic_masses[p]
                            * self.windsoln.soln['rho'])
            else:
                eff_ntot = (self.windsoln.HX[j] / self.windsoln.atomic_masses[j]
                            * self.windsoln.soln['rho'])
            n_neutral = eff_ntot * self.windsoln.soln['Ys_'+sp_name]
            nn = n_neutral*np.diff(self.windsoln.soln['r'],prepend=self.windsoln.Rp)
            #goal self-consistent boundary cond.
            if len(r_cm) - sonic_index > 1:
                # Trapezoid rule. A right-endpoint sum underestimates Ncol badly on the coarse outward grid
                goals[j] = np.trapezoid(n_neutral.to_numpy()[sonic_index:], r_cm[sonic_index:])/scale
            else:
                goals[j] = nn.iloc[-1]/scale #no outward integration: estimate only
            #boundary condition in input
            if method == 2:
                currents[j] = self.windsoln.soln['Ncol_'+sp_name][sonic_index]/scale
        if method == 1: 
            currents = self.windsoln.Ncol_sp
        if warning and not self.windsoln.integrate_outward:
            self._normal_print("This is an estimate of Ncol. Cannot converge precisely without outward integration.")
        return currents, goals
        
        
        
    def _quick_calc_heat_cool(self):
        ''' Inexpensively calculates the photoionization heating and PdV cooling as a function of radius. Used to compute the arguments in the complementary error function that enforces the molecular to atomic transition.

            Args: 
                None
            Returns:
                heat (array): photoionization heating rate as a function of radius
                cool (array): PdV cooling rate as a function of radius
        '''
        rho = self.windsoln.soln['rho'].to_numpy()
        n_tot = np.zeros_like(rho)

        Ys_dict = {sp.replace(' ',''): self.windsoln.soln['Ys_'+sp.replace(' ','')].to_numpy()
                   for sp in self.windsoln.species_list}
        unspaced_list = [sp.replace(' ','') for sp in McAtom.formatting_species_list(self.windsoln.species_list)]

        for j, species in enumerate(unspaced_list):
            # Cascade-aware sub-pool density
            p = self.windsoln.chain_parent[j]
            if p >= 0:
                sp_p = unspaced_list[p]
                eff_ntot = ((1.0 - Ys_dict[sp_p])
                            * self.windsoln.HX[p] / self.windsoln.atomic_masses[p]
                            * rho)
            else:
                eff_ntot = (self.windsoln.HX[j] / self.windsoln.atomic_masses[j] * rho)
            n_tot += eff_ntot
            # Absorbing (neutral/lower) state density
            self.windsoln.soln['n_'+species] = Ys_dict[species] * eff_ntot

        n_HII = (1 - self.windsoln.soln['Ys_HI']) * self.windsoln.soln['n_HI']

        # Multifrequency calculations
        background_ioniz_frac = n_HII / n_tot  # only based on H fraction
        background_ioniz_frac[background_ioniz_frac < 0] = 1e-10

        # Re-written for speed, so most is reshaping
        heating_rate = np.zeros((len(self.windsoln.soln), self.windsoln.nspecies))
        total_heating = np.zeros(len(self.windsoln.soln))

        Ncol_arr = self.windsoln.soln.iloc[:, 4+self.windsoln.nspecies:4+2*self.windsoln.nspecies]
        Ncol_arr[Ncol_arr < 0] = 0
        sigmas = self.windsoln.sim_spectrum.iloc[:, 2:2+self.windsoln.nspecies]
        taus = np.dot(Ncol_arr, sigmas.T)
        wPhi = np.multiply(np.tile(self.windsoln.sim_spectrum['wPhi'], (len(taus), 1)),
                           np.exp(-taus)) * self.windsoln.Ftot

        # Adapted from Mocassin (Shull & Steenberg 1985)
        frac_in_heat = 0.9971 * (1 - pow(1-pow(background_ioniz_frac, 0.2663), 1.3163))
        for s, species in enumerate(self.windsoln.species):
            E_matrix    = np.tile(self.windsoln.E_wl, (len(background_ioniz_frac), 1))
            sig_matrix  = np.tile(sigmas.iloc[:, s], (len(background_ioniz_frac), 1))
            # n_abs*sigma*wPhi is already species s's share of the absorbed photons (no extra opacity fraction)
            E0_matrix = E_matrix - self.windsoln.ion_pot[s]

            heatfrac_matrix = (np.tile(frac_in_heat, (len(self.windsoln.E_wl), 1))).T.copy()
            heatfrac_matrix[E0_matrix < 6.408707e-11] = 1

            heating_rate[:, s] = np.sum(heatfrac_matrix * E0_matrix * sig_matrix * wPhi, axis=1)
            # n_abs = absorbing-state (neutral/lower) density for this species slot
            n_abs = self.windsoln.soln['n_'+species]
            heating_rate[:, s] *= n_abs

        heat = np.sum(heating_rate, axis=1)

        P = self.windsoln.soln['rho'] * const.kB * self.windsoln.soln['T'] / (self.windsoln.molec_adjust * const.mH)
        cool = P * self.windsoln.soln['v'] / self.windsoln.soln['rho']
        cool *= np.gradient(self.windsoln.soln['rho'], self.windsoln.soln['r'])

        return heat, cool
    
    def ramp_molec_adjust(self,goal):
        """Ramps the mean molecular weight adjustment factor (molec_adjust) to a goal value (e.g., 2.3 for an H2 atmosphere, 16 for an H20, etc.).

        Args:
            goal (float): The target value for molec_adjust.
        
        Returns:
            int: 0 if successful, 1 if failed to ramp.
        """
        if self.windsoln.molec_layer == 0:
            self.windsoln.molec_adjust = goal
            self._normal_print("Updated, but this will have no effect on the current solution, as molecular layer is turned off. (Run turn_on_molecular_layer('both' or 'molec_only')).")
            return 0
        ptuple = list(self.windsoln.physics_tuple) #list, not np.copy: tuple is ragged
        fails = 0
        while abs(self.windsoln.molec_adjust-goal)/goal > 0.01:
            #attempt the goal from the last converged molec_adjust (run_wind updates self.windsoln.molec_adjust)
            current_molec_adjust = self.windsoln.molec_adjust
            delta = goal - current_molec_adjust
            ptuple[2] = goal
            self.inputs.write_physics_params(*ptuple)
            while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                delta /= 2
                fails += 1
                if fails > 5:
                    self._normal_print(f"Failed to ramp molec_adjust to {goal}. Current molec_adjust: {self.windsoln.molec_adjust}.")
                    return 1
                step_molec_adjust = current_molec_adjust + delta
                self._raster_print(f'Ramping molec_adjust. Trying factor of {step_molec_adjust:.2f}')
                ptuple[2] = step_molec_adjust
                self.inputs.write_physics_params(*ptuple)

        self._normal_print(f'Successfully ramped molec_adjust to {goal}.')
        return 0
    
    
    
    def turn_off_molecular_layer(self,kind='both'):
        """
        Turns off the molecular layer below R_XUV (sets bolo_heat_cool and/or molec_layer flags to 0). Appropriate when R_XUV ~ R_min.

        Args:
            kind (str, optional): 'bolo_only' to turn off only bolometric heating/cooling, 'molec_only' to turn off only mean molecular weight adjustment, 'both' to turn off both. Defaults to 'both'.

        Returns:
            int: 0 if successful, 1 if failed to turn off.
        """
        self.load_planet(self.wpath+'saves/windsoln.csv',calc_postfacto=False,
                         print_atmo=False,print_warnings=False)

        if kind == 'bolo_only':
            # Mirrors turn_off_bolo exactly: direct reference to flags_tuple,
            # snapshot bolo_flag before the jump, halve delta on each failure.
            if self.windsoln.bolo_heat_cool == 1:
                self._raster_print('  ...Turning off bolometric heating/cooling.')
            while self.windsoln.bolo_heat_cool > 0:
                flags     = self.windsoln.flags_tuple
                bolo_flag = np.copy(flags[3])
                delta     = -flags[3]
                flags[3]  = 0
                self.inputs.write_flags(*flags)
                fail = 0
                while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                    fail += 1
                    if fail > 5:
                        self._normal_print(f"WARNING: Failed to turn off bolometric heating/cooling. This is unusual. Current multiplicative factor: {self.windsoln.bolo_heat_cool}. Goal: 0.")
                        self.windsoln.flags_tuple[3] = 1
                        self.inputs.write_flags(*self.windsoln.flags_tuple)
                        return 1
                    delta   /= 2
                    flags[3] = bolo_flag + delta
                    self._raster_print(f'Turning off bolometric heating & cooling. Trying factor of {flags[3]:.2f}')
                    self.inputs.write_flags(*flags)
            self._raster_print('  ...Successfully turned off bolometric heating/cooling\n')
            return 0

        elif kind == 'molec_only':
            # Same pattern as turn_off_bolo but targeting molec_layer (flags index 5).
            if self.windsoln.molec_layer == 1:
                self._raster_print('  ...Turning off molecular layer.')
            while self.windsoln.molec_layer > 0:
                flags      = self.windsoln.flags_tuple
                molec_flag = np.copy(flags[7])
                delta      = -flags[7]
                flags[7]   = 0
                self.inputs.write_flags(*flags)
                fail = 0
                while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                    fail += 1
                    if fail > 5:
                        self._normal_print(f"WARNING: Failed to turn off molecular layer. This is unusual. Current multiplicative factor: {self.windsoln.molec_layer}. Goal: 0.")
                        self.windsoln.flags_tuple[7] = 1
                        self.inputs.write_flags(*self.windsoln.flags_tuple)
                        return 1
                    delta   /= 2
                    flags[7] = molec_flag + delta
                    self._raster_print(f'Turning off molecular layer. Trying factor of {flags[7]:.2f}')
                    self.inputs.write_flags(*flags)
            self._raster_print('  ...Successfully turned off molecular layer\n')
            return 0

        elif kind == 'both':
            # Two sequential turn_off_bolo-style ramps: bolo first, then molec.
            # Running them sequentially (rather than simultaneously) lets each
            # flag find its own convergent step size independently.
            if (self.windsoln.bolo_heat_cool == 1) or (self.windsoln.molec_layer == 1):
                self._raster_print('  ...Turning off molecular layer (mmw adjustment and bolometric heating/cooling).')
            while self.windsoln.bolo_heat_cool > 0 or self.windsoln.molec_layer > 0:
                flags     = self.windsoln.flags_tuple
                bolo_flag = np.copy(flags[3])
                molec_flag = np.copy(flags[7])
                delta     = -flags[3]
                delta_molec = -flags[7]
                flags[3]  = 0
                flags[7]  = 0
                self.inputs.write_flags(*flags)
                fail = 0
                while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                    fail += 1
                    if fail > 5:
                        self._normal_print(f"WARNING: Failed to turn off molecular layer. This is unusual. Current multiplicative factor: {self.windsoln.bolo_heat_cool}. Goal: 0.")
                        self.windsoln.flags_tuple[3] = 1
                        self.windsoln.flags_tuple[7] = 1
                        self.inputs.write_flags(*self.windsoln.flags_tuple)
                        return 1
                    delta   /= 2
                    delta_molec   /= 2
                    flags[3] = bolo_flag + delta
                    flags[7] = molec_flag + delta_molec
                    self._raster_print(f'Turning off molecular layer. Trying factor of {flags[3]:.2f}')
                    self.inputs.write_flags(*flags)
            # --- bolo ---
            # while self.windsoln.bolo_heat_cool > 0:
            #     flags     = self.windsoln.flags_tuple
            #     bolo_flag = np.copy(flags[3])
            #     delta     = -flags[3]
            #     flags[3]  = 0
            #     self.inputs.write_flags(*flags)
            #     fail = 0
            #     while self.run_wind(expedite=True,calc_postfacto=False) != 0:
            #         fail += 1
            #         if fail > 5:
            #             self._normal_print(f"WARNING: Failed to turn off bolometric heating/cooling. This is unusual. Current multiplicative factor: {self.windsoln.bolo_heat_cool}. Goal: 0.")
            #             self.windsoln.flags_tuple[3] = 1
            #             self.windsoln.flags_tuple[7] = 1
            #             self.inputs.write_flags(*self.windsoln.flags_tuple)
            #             return 1
            #         delta   /= 2
            #         flags[3] = bolo_flag + delta
            #         self._raster_print(f'Turning off bolometric heating & cooling. Trying factor of {flags[3]:.2f}')
            #         self.inputs.write_flags(*flags)
            # # --- molec ---
            # while self.windsoln.molec_layer > 0:
            #     flags      = self.windsoln.flags_tuple
            #     molec_flag = np.copy(flags[7])
            #     delta      = -flags[7]
            #     flags[7]   = 0
            #     self.inputs.write_flags(*flags)
            #     fail = 0
            #     while self.run_wind(expedite=True,calc_postfacto=False) != 0:
            #         fail += 1
            #         if fail > 5:
            #             self._normal_print(f"WARNING: Failed to turn off molecular layer. This is unusual. Current multiplicative factor: {self.windsoln.molec_layer}. Goal: 0.")
            #             self.windsoln.flags_tuple[7] = 1
            #             self.inputs.write_flags(*self.windsoln.flags_tuple)
            #             return 1
            #         delta   /= 2
            #         flags[7] = molec_flag + delta
            #         self._raster_print(f'Turning off molecular layer. Trying factor of {flags[7]:.2f}')
            #         self.inputs.write_flags(*flags)
            self._raster_print('  ...Successfully turned off bolometric heating/cooling and molecular layer\n')
            return 0

        else:
            self._normal_print(f"Invalid kind argument: {kind}. Must be 'bolo_only', 'molec_only', or 'both'.")
            return 1

    
    def turn_on_molecular_layer(self,kind='both',_called_in_polish=False):
        """
        Turns on the molecular layer below R_XUV (sets bolo_heat_cool and/or molec_layer flags to 1). Appropriate when R_XUV > R_min.
        Reminder: To change the mean molecular weight adjustment (molec_adjust), run ramp_base_bcs(molec_adjust). To change the IR and visible opacities that govern the bolometric heating and cooling, run ramp_base_bcs(Kappa_IR, Kappa_opt).

        Args:
            kind (str, optional): 'bolo_only' to turn on only bolometric heating/cooling, 'molec_only' to turn on only mean molecular weight adjustment, 'both' to turn on both. Defaults to 'both'.

        Returns:
            int: 0 if successful, 1 if failed to turn on molecular layer.
        """
        v_drop,rate,__,drop_idx = self._erf_velocity(return_idx=True,polish=True)
        if drop_idx < 10:
            if _called_in_polish:
                self._normal_print("*Current simulation Rmin nearly or fully inside of wind. Aborting turning on molecular layer. To override, run sim.turn_on_molecular_layer().")
                return 0 #not a failure: the layer is correctly left off
        self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-1],[v_drop,rate])
        fail = 0
        if kind == 'bolo_only':
            # Mirrors turn_on_bolo exactly: direct reference to flags_tuple,
            # step toward 1 then fall back by 0.1/fail on each failure.
            while self.windsoln.bolo_heat_cool < 1:
                if fail == 6:
                    self._normal_print("Warning: Ramping will proceed slowly below this step size and is very likely to fail. ")
                flags    = self.windsoln.flags_tuple
                delta    = 1 - self.windsoln.bolo_heat_cool
                flags[3] += delta
                self.inputs.write_flags(*flags)
                self._raster_print(f'Ramping back in bolometric heating & cooling. Trying factor of {flags[3]:.2f}')
                while self.run_wind(calc_postfacto=False) != 0:
                    flags[3] = self.windsoln.bolo_heat_cool + 0.1/2**fail
                    self._raster_print(f'Ramping back in bolometric heating & cooling. Trying factor of {flags[3]:.2f}')
                    self.inputs.write_flags(*flags)
                    if fail > 10:
                        self._normal_print("Warning: Bolometric heating/cooling failed to ramp back in.")
                        return 1
                    fail += 1
            self._normal_print("  Bolometric heating/cooling successfully ramped back in.")
            return 0

        elif kind == 'molec_only':
            # Same pattern as turn_on_bolo but targeting molec_layer (flags index 5).
            fail = 0
            while self.windsoln.molec_layer < 1:
                flags    = self.windsoln.flags_tuple
                delta    = 1 - self.windsoln.molec_layer
                flags[7] += delta
                self.inputs.write_flags(*flags)
                self._raster_print(f'Ramping back in molecular layer. Trying factor of {flags[7]:.2f}')
                while self.run_wind(calc_postfacto=False) != 0:
                    if fail == 6:
                        self._normal_print("Warning: Ramping will proceed slowly below this step size and is very likely to fail. ")
                    flags[7] = self.windsoln.molec_layer + 0.1/2**fail
                    self._raster_print(f'Ramping back in molecular layer. Trying factor of {flags[7]:.2f}')
                    self.inputs.write_flags(*flags)
                    if fail > 10:
                        self._normal_print("Warning: Mean molecular weight adjustment failed to ramp back in.")
                        return 1
                    fail += 1
        
            self._normal_print("  Mean molecular weight adjustment successfully ramped back in.")
            return 0

        elif kind == 'both':
            # Two sequential turn_on_bolo-style ramps: bolo first, then molec.
            # --- bolo ---
            delta        = 1 - self.windsoln.bolo_heat_cool
            delta_molec  = 1 - self.windsoln.molec_layer
            fail = 0
            while self.windsoln.bolo_heat_cool < 1:
                flags    = self.windsoln.flags_tuple
                # delta    = 1 - self.windsoln.bolo_heat_cool
                flags[3] += delta
                # delta_molec    = 1 - self.windsoln.molec_layer
                flags[7] += delta_molec
                self._raster_print(f'    Ramping back in bolometric heating & cooling. Trying factor of {flags[3]:.5f}')
                self.inputs.write_flags(*flags)
                while self.run_wind(calc_postfacto=False) != 0:
                    if fail == 6:
                        self._normal_print("Warning: Ramping will proceed slowly below this step size and is very likely to fail. ")
                    # self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-1],self._erf_velocity())
                    delta = 0.1/2**fail
                    delta_molec = 0.1/2**fail
                    flags[3] = self.windsoln.bolo_heat_cool + delta
                    flags[7] = self.windsoln.molec_layer + delta_molec
                    self._raster_print(f'    Ramping back in bolometric heating & cooling. Trying factor of {flags[3]:.5f}')
                    self.inputs.write_flags(*flags)
                    if fail > 10:
                        self._normal_print("Warning: molecular layer failed to ramp back in.")
                        return 1
                    fail += 1
            # --- molec ---
            # while self.windsoln.molec_layer < 1:
            #     flags    = self.windsoln.flags_tuple
            #     delta    = 1 - self.windsoln.molec_layer
            #     flags[7] += delta
            #     self.inputs.write_flags(*flags)
            #     fail = 0
            #     while self.run_wind(calc_postfacto=False) != 0:
            #         fail += 1
            #         flags[7] = self.windsoln.molec_layer + 0.1/fail
            #         self._raster_print(f'Ramping back in molecular layer. Trying factor of {flags[7]:.2f}')
            #         self.inputs.write_flags(*flags)
            #         if fail > 10:
            #             self._normal_print("Warning: Molecular layer failed to ramp back in.")
            #             return 1
            self._normal_print("  ...Succesfully turned on bolometric heating/cooling and molecular layer.")
            return 0

        else:
            self._normal_print(f"Invalid kind argument: {kind}. Must be 'bolo_only', 'molec_only', or 'both'.")
            return 1
        
    def _erf_velocity(self,return_idx=False,_called_in_ramp_bcs=False, 
                     polish=False,width_factor=0, called_in_mol_layer=False):
        """
        Defines the drop-off radius of the complementary error function that governs the drop-off of bolometric heating/cooling and the mean molecular weight in the isothermal part of the wind as photoionization heating begins to dominate and the atmosphere becomes atomic and non-isothermal.

        Args:
            return_idx (bool, optional): If True, returns radial index where drop-off occurs. Defaults to False.
            _called_in_ramp_bcs (bool, optional): Avoids recursion of ramping bases if called in ramp_base_bcs. Defaults to False.
            polish (bool, optional): If True, computes full bolometric heating/cooling and photoionization heating curves for improved accuracy. Defaults to False.
            width_factor (float, optional): Sets width in radius space over which the erfc drops off as a factor of scaleheight at the transition index (Hsc). If 0, uses current width of transition in Hsc. Defaults to 0.

        Returns:
            float: Velocity at location of drop-off in units of cm/s.
            float: Rate of drop-off.
            tuple (optional): If return_idx=True, also returns (width_factor, drop_idx).
        """
                    
        #now turns off boloheat/cool if sim base not deep enough
        if polish == False:
            heat, cool = self._quick_calc_heat_cool()
        if polish == True:
            self.windsoln.add_user_vars(expedite=True)
            heat = self.windsoln.soln['heat_ion']
            cool = self.windsoln.soln['cool_PdV']
        v = self.windsoln.soln_norm['v']
        r = self.windsoln.soln_norm['r']

        try:
            #finds where photoion heating first starts to dominate over PdV cool
            # drop_index = np.where(heat>-cool)[0][0]
            drop_index = np.where(heat[10:]>-cool[10:])[0][0]-10
            if drop_index < 0:
                drop_index = 0
        except IndexError:
            drop_index = 0 
        
        #Drop-off rate / gradient of erf
        def rate_calc(idx,width_factor):
            #Approximate pressure scaleheight at drop radius in units of Rp
            self.windsoln.calc_mu()
            Hsc =  const.kB*self.windsoln.soln['T'].iloc[idx]*self.windsoln.soln['r'].iloc[idx]**2
            Hsc /= (self.windsoln.soln['mu'].iloc[idx]*const.G*self.windsoln.Mp*self.windsoln.Rp)
            #Compute the desired rate of erfc drop-off as 
            if idx >= 10:
                slope = (v[idx+10] - v[idx-10])/(r[idx+10] - r[idx-10])
            else:
                slope = (v[idx+10] - v[idx])/(r[idx+10] - r[idx])
            width = width_factor*Hsc 
            rate = slope*width
            return rate
            
        #if user does not specify a width_factor, will use the current approximate value
        current_rate = self.windsoln.erf_drop[1]
        Hsc =  const.kB*self.windsoln.soln['T'][drop_index]*self.windsoln.soln['r'][drop_index]**2
        Hsc /= (self.windsoln.calc_mu()[drop_index]*const.G*self.windsoln.Mp*self.windsoln.Rp)
        if drop_index >= 10:
            slope = (v[drop_index+10] - v[drop_index-10])/(r[drop_index+10] - r[drop_index-10])
        else:
            slope = (v[drop_index+10] - v[drop_index])/(r[drop_index+10] - r[drop_index])
#         self._normal_print('drop index',drop_index)
        current_width = current_rate / (slope*Hsc)
        if width_factor == 0:
            width_factor = current_width
        if width_factor >= 15:
            width_factor = 15
        #If this is being called inside of the ramping function, do this 
        #to avoid recursion
        if (drop_index<=10) and (_called_in_ramp_bcs==True):
            if return_idx==False:
                return v[0],rate_calc(0,width_factor)
            else:
                return v[0],rate_calc(0,width_factor),width_factor,0
        if (drop_index<=10) and (called_in_mol_layer==True):
            if return_idx==False:
                return v[0],rate_calc(0,width_factor)
            else:
                return v[0],rate_calc(0,width_factor),width_factor,0
        elif (drop_index<=10):# and (self.failed_deeper_bcs_ramp==True):
            if (self.windsoln.molec_adjust > 0) and (self.try_turning_off):
                # print(self.windsoln.molec_adjust)
                self._raster_print("\nCurrent simulation Rmin nearly or fully inside of wind. Molecular layer will be turned off.\n")
                self.turn_off_molecular_layer()
                self.try_turning_off=False
                if return_idx==False:
                    return v[0],rate_calc(0,width_factor)
                else:
                    return v[0],rate_calc(0,width_factor),width_factor,0
        rate = rate_calc(drop_index,width_factor)
        #If none of the above conditions are triggered, simply return v
        if return_idx == True:
            return v[drop_index],rate,width_factor,drop_index
        else:
            return v[drop_index],rate   
  
    def turn_on_conduction(self):
        """Turns on conduction. Note: not recommended to ramp to other solutions with conduction on, as it can cause stiffness and long runtimes. If ramping is stuck, try turning on conduction after ramping is complete."
        
        Arguments:
            None
        """
        if self.windsoln.conduction == 1:
            self._normal_print("Conduction already on. Returning.")
            return 0
        flags = list(self.windsoln.flags_tuple)
        flags[4] = 1  # conduction
        self.inputs.write_flags(*flags,integrate_out=self.windsoln.flags_tuple[0])
        _m   = len(self.windsoln.soln['q'][self.windsoln.soln['q']<=1])
        _rho = 10**np.floor(np.log10(self.windsoln.rho_rmin*0.1))
        self.inputs.write_solver_params(_m, itmax=10000, rhoscale=_rho)
        self._normal_print("Turned on conduction and set ITMAX=10000.\n(Expect longer runtimes. Not advised to ramp with conduction on.)\n Now running...")
        return self.run_wind()

    def turn_off_conduction(self):
        """Turns off conduction.

        Arguments:
            None
        """
        if self.windsoln.conduction == 0:
            self._normal_print("Conduction already off. Returning.")
            return 0
        flags = list(self.windsoln.flags_tuple)
        flags[4] = 0  # conduction
        self.inputs.write_flags(*flags,integrate_out=self.windsoln.flags_tuple[0])
        _m   = len(self.windsoln.soln['q'][self.windsoln.soln['q']<=1])
        _rho = 10**np.floor(np.log10(self.windsoln.rho_rmin*0.1))
        self.inputs.write_solver_params(_m, itmax=100, rhoscale=_rho)
        self._normal_print("Turned off conduction and reset ITMAX=100.\n Now running...")
        return self.run_wind()

    def _has_metals(self):
        """Returns True if any element heavier than He is present in the current windsoln."""
        return any(el not in ('H', 'He') for el in self.windsoln.element_list)

    def _set_cooling_flag(self, flag_idx, value, name):
        """
        Shared engine for turn_on/off_recombo_cool() and turn_on/off_freefree_cool().

        The recombo_cool (flags index 5) and free_free_cool (flags index 6) flags are written
        to inputs/flags.inp as integers, so they cannot be ramped fractionally like
        bolo_heat_cool or molec_layer. The flag is therefore switched in one jump. If the
        direct jump fails, Ncol_sp is raised x10 (a common fix for numerical stiffness) and the
        jump is retried. On failure, the original flags and BCs are restored.

        Args:
            flag_idx (int): Index in flags_tuple (5 = recombo_cool, 6 = free_free_cool).
            value (int): 1 to turn on, 0 to turn off.
            name (str): Human-readable name for printouts.

        Returns:
            int: 0 if successful, 1 if failed (original flags restored),
                 4 if switched but outward integration failed (see integrate_out()).
        """
        if int(self.windsoln.flags_tuple[flag_idx]) == value:
            self._normal_print(f"{name} already {'on' if value else 'off'}. Returning.")
            return 0
        if self._has_metals():
            self._normal_print(f"WARNING: Metals are present. Free-free and recombination cooling both scale strongly\n"
                               f"         with metallicity, so switching {name} {'on' if value else 'off'} in one step may fail.\n"
                               f"         If it does, try toggling it on an H/He solution first, then add_metals().")
        orig_flags = list(self.windsoln.flags_tuple)
        orig_bcs   = list(self.windsoln.bcs_tuple)
        integrate_out_after = bool(orig_flags[0])

        flags = list(orig_flags)
        flags[flag_idx] = value
        # Do NOT use run_wind(expedite=True): it rewrites flags.inp from the *old* windsoln flags.
        self.inputs.write_flags(*flags, integrate_out=False)
        self._raster_print(f"  ...Turning {'on' if value else 'off'} {name}.")
        result = self.run_wind(calc_postfacto=False)

        if result not in (0, 4):
            self._raster_print(f"  ...Direct switch failed. Raising Ncol_sp x10 and retrying.")
            self.inputs.write_flags(*flags, integrate_out=False)
            result = self.raise_Ncol_sp(by_factor=10, expedite=False)
            if result in (0, 4):
                self.converge_Ncol_sp(expedite=True, quiet=True)

        if result not in (0, 4):
            self.inputs.write_bcs(*orig_bcs)
            self.inputs.write_flags(*orig_flags, integrate_out=orig_flags[0])
            self._normal_print(f"WARNING: Failed to turn {'on' if value else 'off'} {name}. Original flags and BCs restored.")
            return 1

        self.converge_Ys_rmin(quiet=True) #ionization balance at base shifts with cooling
        if integrate_out_after:
            result = self.integrate_out(quiet=True)
            if result != 0:
                self._normal_print(f"  {name} turned {'on' if value else 'off'}, but outward integration failed. Try converge_Rmax().")
                return 4
        self._normal_print(f"  {name} successfully turned {'on' if value else 'off'}.")
        return 0

    def turn_on_recombo_cool(self):
        """
        Turns on recombination cooling (flags index 5). Switched in a single step, since the
        flag is an integer and cannot be ramped fractionally.
        Note: recombination cooling scales strongly with metallicity; if metals are present,
        switching may fail. Toggle on an H/He solution first, then add metals.

        Returns:
            int: 0 if successful, 1 if failed (original flags restored), 4 if outward integration failed.
        """
        return self._set_cooling_flag(5, 1, 'Recombination cooling')

    def turn_off_recombo_cool(self):
        """
        Turns off recombination cooling (flags index 5).

        Returns:
            int: 0 if successful, 1 if failed (original flags restored), 4 if outward integration failed.
        """
        return self._set_cooling_flag(5, 0, 'Recombination cooling')

    def turn_on_freefree_cool(self):
        """
        Turns on free-free (bremsstrahlung) cooling (flags index 6). Switched in a single step,
        since the flag is an integer and cannot be ramped fractionally.
        Note: free-free cooling scales strongly with metallicity; if metals are present,
        switching may fail. Toggle on an H/He solution first, then add metals.

        Returns:
            int: 0 if successful, 1 if failed (original flags restored), 4 if outward integration failed.
        """
        return self._set_cooling_flag(6, 1, 'Free-free cooling')

    def turn_off_freefree_cool(self):
        """
        Turns off free-free (bremsstrahlung) cooling (flags index 6).

        Returns:
            int: 0 if successful, 1 if failed (original flags restored), 4 if outward integration failed.
        """
        return self._set_cooling_flag(6, 0, 'Free-free cooling')

        
    def raise_Ncol_sp(self,to_total=0.8,by_factor=0,expedite=False):
        """
        Increase per-species column density at the sonic point. This is distinct from converging Ncol_sp. Too low of Ncol_sp may cause numerical instability, so if ramping is stuck, try raising Ncol_sp. Can also diagnose by plotting six_panel_plot—if Ncol_sp drops off sharply after the sonic point for several species, this may be the source of numerical instability.

        Args:
            to_total (float, optional): If by_factor=0, raises sum(Ncol_sp) until it equals to_total. Defaults to 0.8.
            by_factor (float, optional): If not 0, multiplies Ncol_sp by this factor. Defaults to 0.
            expedite (bool, optional): If True, does not integrate out. Defaults to False.

        Returns:
            int: Status code from run_wind.
        """
        if by_factor == 0:
            self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                     to_total*(self.windsoln.Ncol_sp/sum(self.windsoln.Ncol_sp)), 
                     self.windsoln.bcs_tuple[-1])
        else:
            self.inputs.write_bcs(*self.windsoln.bcs_tuple[:-2],
                     by_factor*self.windsoln.Ncol_sp, 
                     self.windsoln.bcs_tuple[-1])
        result = self.run_wind(expedite=expedite)
        if result not in (0, 4):
            # Relaxation failed, so windsoln is unchanged. Restore its Ncol_sp in bcs.inp, otherwise
            # the next run_wind() silently retries the boundary condition that just failed.
            self.inputs.write_bcs(*self.windsoln.bcs_tuple)
        return result


    def turn_off_tidal_grav(self):
        """
        Turns off the tidal gravity.

        Returns:
            int: 0 if successful, 1 if failed to turn off.
        """
        flags = list(self.windsoln.flags_tuple)
        flag = flags[1]  # tidalforce
        stepsize=0.1
        fail = 0
        while np.round(flag,4) > 0:
            flag+= -stepsize
            self._raster_print(f'  Trying {flag:.4f} x tidal grav term')
            flags[1] = flag
            self.inputs.write_flags(*flags,integrate_out=False)
            if self.run_wind() == 0:
                continue
            else:
                flag+=stepsize #reset to last working
                stepsize/=10
                fail += 1
                if fail > 4:
                    flags[1] = flag
                    self.inputs.write_flags(*flags,integrate_out=False)
                    self._normal_print(f'  Failed to turn off tidal gravity. Current: {flag:.4f} x tidal grav term.')
                    return 1
                self._raster_print(f'  Failed. Trying smaller stepsize {stepsize:.4f}.')
        self._normal_print('  Success! Tidal gravity turned off.')
        return 0
    
    def turn_off_line_cool(self):
        """
        Turns off metal line cooling, including Lyman-alpha cooling.

        Args:
            None
        Returns:
            None
        """
        flags = np.copy(self.windsoln.flags_tuple)
        flags[2] = 0
        self.inputs.write_flags(*flags)

        return self.run_wind(calc_postfacto=False)

        
    def ramp_T_rmin(self, goal_T,integrate_out=False,_called_in_polish=False):
        """
        Ramps normalized temperature at Rmin.

        Args:
            goal_T (float): Goal temperature at Rmin in units of 1e4 K.
            integrate_out (bool, optional): If True, integrates out after ramping. Defaults to False.

        Returns:
            int: 0 if successful, 1 if failed to converge.
        """
        T_scale = self.windsoln.scales_dict['T']
        if goal_T > 1.1:
            self._normal_print("WARNING: T should be in units of 1e4 K. Returning...")
            return 
        while (abs(1.-self.windsoln.T_rmin/goal_T) > 1e-10):
            bcs_tuple = self.windsoln.bcs_tuple
            bcs_tuple[3] = goal_T
            self.inputs.write_bcs(*bcs_tuple)
            failed = 0
            self._raster_print(f'..T_rmin {self.windsoln.T_rmin*T_scale:.0f}, goal {goal_T*T_scale:.0f}')
            while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                failed += 1
                delta_T = (bcs_tuple[3]-self.windsoln.T_rmin)/2
                bcs_tuple[3] = self.windsoln.T_rmin+delta_T
                self.inputs.write_bcs(*bcs_tuple)
                self._raster_print(f'..T_rmin {self.windsoln.T_rmin*T_scale:.0f}, '
                      f'try {bcs_tuple[3]*T_scale:.0f}')
                if failed > 15:
                    self._normal_print("\nStruggling to substep towards new T_rmin")
                    return 1
        self._raster_print(f"   Successfully converged T_rmin to {self.windsoln.T_rmin*T_scale:.0f}")
        if _called_in_polish==False:
            self.converge_mol_atomic_transition(_called_in_ramp_bcs=True)        
        if integrate_out==True:
            self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=True)
            return self.run_wind()
        else:
            return 0
    
    
    
    def ramp_Rmin(self,goal_Rmin,integrate_out=False,_called_in_polish=False):
        """
        Ramps normalized Rmin, where Rmin is the base of the simulation and should ideally be a radius "below the wind", i.e., in the molecular region below ~1 microbar.

        Args:
            goal_Rmin (float): The desired Rmin value in normalized units of Rp.
            integrate_out (bool, optional): If True, integrates out to Coriolis radius after ramping. Defaults to False.

        Returns:
            int: 0 if successful, 1 if failed to converge.
        """
        if goal_Rmin > 30:
            self._normal_print("WARNING: Rmin should be in units of Rp. Returning...")
            return
        current_Rmin = self.windsoln.Rmin
#         goal_Rmin    = self.find_base_bcs()[0]
        delta = 0.02 
        if goal_Rmin < current_Rmin:
            delta *= -1
        while (abs(1.-self.windsoln.Rmin/goal_Rmin) > 5e-3):
            bcs_tuple = self.windsoln.bcs_tuple
            if abs(goal_Rmin - current_Rmin) < abs(delta):
                delta = goal_Rmin - current_Rmin
            step_Rmin = current_Rmin + delta
            bcs_tuple[0] = step_Rmin
            self.inputs.write_planet_params(*self.windsoln.planet_tuple)
            self.inputs.write_bcs(*bcs_tuple)
            failed = 0
            self._raster_print(f'..Goal Rmin: {goal_Rmin:.4f}Rp. Current: {self.windsoln.Rmin:.4f}Rp. Trying {step_Rmin:.4f}')
            fail = 0
            result = self.run_wind(expedite=True,calc_postfacto=False)
            while result != 0:
                fail+=1
                if fail==1:
                    self.converge_mol_atomic_transition(_called_in_ramp_bcs=True) #TEST
                if result == 4:
                    self.inputs.write_flags(*self.windsoln.flags_tuple,
                                            integrate_out=False)
                    self._normal_print("Turning off outward integration temporarily.")
                else:
                    bcs_tuple = self.windsoln.bcs_tuple
                    step_Rmin = current_Rmin + delta/(fail+1)
                    bcs_tuple[0] = step_Rmin
                    self.inputs.write_planet_params(*self.windsoln.planet_tuple)
                    self._raster_print(f'..Fail {fail:d}: Rmin {current_Rmin:.5g}Rp, trying {step_Rmin:.5g}Rp')
                    self.inputs.write_bcs(*bcs_tuple)
                if fail > 10:
                    self._normal_print(f"   Failed at {current_Rmin} Rp. Goal {goal_Rmin} Rp.")
                    return 1
                result = self.run_wind(expedite=True,calc_postfacto=False)
            current_Rmin = self.windsoln.Rmin
        self._raster_print(f"   Successfully converged Rmin to {self.windsoln.Rmin:.6f} Rp.\n")
        # self.converge_mol_atomic_transition(_called_in_ramp_bcs=True) #TEST
        if _called_in_polish==False:
            self.converge_mol_atomic_transition(_called_in_ramp_bcs=True)
        if integrate_out==True:
            self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=True)
            return self.run_wind()
        else:
            return 0
    
    
    
    def ramp_rho_rmin(self,goal_rho,integrate_out=False,_called_in_polish=False):
        """
        Ramps to normalized mass density at Rmin.

        Args:
            goal_rho (float): The desired rho value in normalized units of RHO0 (found in src/defs.h, default 1e-15).
            integrate_out (bool, optional): If True, integrates out to Coriolis radius after ramping. Defaults to False.

        Returns:
            int: 0 if successful, 1 if failed to converge.
        """
        rho_scale = self.windsoln.scales_dict['rho']
        if goal_rho < 10:
            self._normal_print("WARNING: Rho should be in units of RHO0 =  %.0e ~nBAR*MH/K/T0"%rho_scale)
            return
        failed = 0
        OOM_old = np.copy(np.floor(np.log10(self.windsoln.rho_rmin)))
        while (abs(1.-self.windsoln.rho_rmin/goal_rho) > 1e-10):
            # OOM_current = np.floor(np.log10(self.windsoln.rho_rmin))
            OOM_current = np.floor(np.log10(goal_rho)) #new: 11/11/25
            if OOM_old != OOM_current:
                # RHOSCALE is now a runtime variable read from tech_params.inp on each
                # run_wind() call — no defs.h rewrite or recompile needed.
                new_RHOSCALE = 10**np.floor(np.log10(goal_rho*0.1))
                _m  = len(self.windsoln.soln['q'][self.windsoln.soln['q'] <= 1])
                _it = int(1e3) if self.windsoln.conduction == 1 else 100
                self.inputs.write_solver_params(_m, _it, new_RHOSCALE)
                self._normal_print(
                    f'..RHOSCALE updated to {new_RHOSCALE:.1e} for new rho_rmin order of magnitude.')
                OOM_old = np.copy(OOM_current)

            if failed > 2:
                bcs_tuple = list(self.windsoln.bcs_tuple) #copy, so the solution's own BCs are not modified
                bcs_tuple[2] = self.windsoln.rho_rmin+(goal_rho-self.windsoln.rho_rmin)/(10**failed) #here
                self.inputs.write_bcs(*bcs_tuple)
                self._raster_print(f'  ..Proceeding with smaller stepsize: rho_rmin {self.windsoln.rho_rmin:.5g}, goal {goal_rho:.5g}')
                fail2 = 0
                while self.run_wind(expedite=True,calc_postfacto=False) == 1: 
                    fail2 += 1
                    delta_rho = (bcs_tuple[2]-self.windsoln.rho_rmin)/10**(failed+fail2)
                    bcs_tuple[2] = self.windsoln.rho_rmin+delta_rho
                    self.inputs.write_bcs(*bcs_tuple)
                    self._raster_print(f'  ..Attempt {failed:d}: rho_rmin {self.windsoln.rho_rmin*rho_scale:.3e} g/cm3, '
                          f'try {bcs_tuple[2]*rho_scale:.3e}')
                    if fail2 > 8:
                        self._normal_print("\n  Struggling to substep towards new rho_rmin")
                        return 1
            else:
                bcs_tuple = list(self.windsoln.bcs_tuple)
                bcs_tuple[2] = goal_rho
                self.inputs.write_bcs(*bcs_tuple)
                failed = 0
                self._raster_print(f' ..Goal rho_rmin: {goal_rho*rho_scale:.3e} g/cm3. Current: {self.windsoln.rho_rmin*rho_scale:.3e}.')

                while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                    failed += 1
                    if failed == 1:
                        self.converge_mol_atomic_transition(_called_in_ramp_bcs=True) #TEST
                        # refresh the BCs: converge_mol_atomic_transition just changed erf_drop
                        bcs_tuple = list(self.windsoln.bcs_tuple)
                        bcs_tuple[2] = goal_rho
                    delta_rho = (bcs_tuple[2]-self.windsoln.rho_rmin)/10
                    bcs_tuple[2] = self.windsoln.rho_rmin+delta_rho
                    self.inputs.write_bcs(*bcs_tuple)
                    self._raster_print(f'  ..Attempt {failed:d}: rho_rmin {self.windsoln.rho_rmin*rho_scale:.3e} g/cm3, '
                          f'try {bcs_tuple[2]*rho_scale:.3e}')
                    if failed > 8:
                        self._normal_print("\n  Struggling to substep towards new rho_rmin")
                        return 1
        self._raster_print(f"   Successfully converged rho_rmin to {self.windsoln.rho_rmin*rho_scale:.5e} g/cm3")
        if _called_in_polish==False:
            self.converge_mol_atomic_transition(_called_in_ramp_bcs=True)
        if integrate_out==True:
            self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=True)
            return self.run_wind()
        else:
            return 0
    
    
    
#Spectrum tools    
    def flux_norm(self,goal_flux_in_range,eV_range=[13.6,100],ramp=False,plot=True,
                 integrate_out=True,converge_bcs=True,verbose=False):
        """
        Computes the total flux (across the loaded spectrum range) necessary to achieve the goal_flux_in_range in the eV_range identified. If ramp=True, also ramps the solution to that Ftot.

        Args:
            goal_flux_in_range (float): Desired flux in ergs/s/cm2 in range given by eV_range.
            eV_range (list or array, optional): Range to normalize to in electron volts (13.6-100 is EUV). Defaults to [13.6, 100].
            ramp (bool, optional): If True, ramps the solution to the computed Ftot. Defaults to False.
            plot (bool, optional): If True, plots ramping progress. Defaults to True.
            integrate_out (bool, optional): If True, integrates out to Coriolis radius after ramping. Defaults to True.
            converge_bcs (bool, optional): If True, polishes boundary conditions after ramping. Defaults to True.

        Returns:
            int: 0 if ramp successful or already done, error codes (1, 4, etc.) if ramp unsuccessful.
            float: goal_total_flux if ramp=False (does not ramp).
        """
        euv = np.array(eV_range)*const.eV
        E = self.windsoln.E_wl
        flux_per_bin = self.windsoln.Ftot*self.windsoln.wPhi_wl*E
        current_euv_flux = sum(flux_per_bin[(E>euv[0])&(E<euv[1])])
        ratio = goal_flux_in_range/current_euv_flux
        goal_total_flux = ratio*self.windsoln.Ftot
        if ramp == True:
            if abs(goal_total_flux-self.windsoln.Ftot)/self.windsoln.Ftot > 0.01:
                return self.ramp_var("Ftot",goal_total_flux,make_plot=plot,
                                    converge_bcs=converge_bcs,integrate_out=integrate_out,verbose=verbose)
            else:
                self._normal_print("  Flux ramping already done.")
                return 0
        else:
            return goal_total_flux

        
        
    def ramp_spectrum(self,Fnorm=0.0,norm_spec_range=[],
                      goal_spec_range=[],units='eV',normalize=True,plot=False):
        """
        Ramps stellar spectrum wavelength/energy range to new wavelength/energy range. To change to a monofrequncy spectrum, e.g., at 20 eV, set goal_spec_range=[20] or [20,20] and kind='mono'. (Note: for numerical reason, a ``monofrequency`` spectrum is actually two wavelength bins with the same wavelength and the appropriately normalized wPhi_wl/Ftot.)
        On success, also sets the base neutral fractions of species ionized at the base to their photoionization equilibrium (see converge_Ys_rmin()).

        Args:
            Fnorm (float, optional): Flux in ergs/s/cm2 AT SEMIMAJOR AXIS OF PLANET. If 0.0, flux is normalized to the current value in norm_spec_range. Otherwise, ramps to given Fnorm. Defaults to 0.0.
            norm_spec_range (list or array, optional): Desired range over which to normalize the flux in units of 'units'. Defaults to [].
            goal_spec_range (list or array, optional): Custom upper and lower limits of spectrum in units of 'units'. Defaults to [].
            units (str, optional): Units of range values. Options are 'cm', 'nm', 'eV'. Defaults to 'eV'.
            normalize (bool, optional): If True, flux in new range will be normalized to Fnorm in norm_spec_range. Defaults to True.
            plot (bool, optional): If True, plots ramping progress. Defaults to False.

        Returns:
            int: 0 if ramping successful, 1 if ramping with smaller stepsize unsuccessful, 2 if need to provide Ftot or set norm_flux=True.
                 If the spectrum ramp succeeds, the status of converge_Ys_rmin() is returned instead (0 success, 1 relaxation failed, 2 Ys_rmin not converged, 4 outward integration failed).

        Example:
            >>> ramp_spectrum(1000,norm_spec_range=[13.6,100],goal_spec_range=[13.6,2000],units='eV',normalize=True)
            Will generate a solution with XUV spectrum over 13.6-2000 eV and total integrated flux over 13.6-2000 eV such that the flux in the norm_spec_range (13.6-100 eV) is 1000 ergs/s/cm^2. 
        """
        # Note: does NOT call self.load_spectrum(). That reconstructs self.spectrum
        # (a McAstro glq_spectrum wrapper) by forcing the *current* windsoln's own
        # spectral span onto it via set_resolved()/set_normalized()/set_window().
        # For a monofrequency windsoln that span is degenerate (lob==upb), and the
        # glq_spectrum smoothing/binning pipeline (truncate_spectrum -> normalize ->
        # smooth_spectrum -> set_abscissas) cannot handle a zero-width window, so it
        # errors out. Everything ramp_spectrum() actually needs from a "current
        # spectrum" (its normalized/resolved span, wl_norm) is already available
        # directly off self.windsoln, with no need to reconstruct/re-smooth it via
        # glq_spectrum. glq_spectrum is only genuinely required below when we build a
        # spectrum() object for the *goal* (multifrequency) range, which is never
        # degenerate here (see `spec = spectrum(...)` further down).
        mono=False
        wl_norm = 1e-7

        if len(goal_spec_range) == 1:
            goal_spec_range = np.array([goal_spec_range[0],goal_spec_range[0]])
            mono=True

        ons = np.copy(self.windsoln.spec_normalized/wl_norm)
        
        if self.windsoln.nspecies > 4:
            self._normal_print("WARNING: Ramping spectrum with large number of metals can be expensive and fail.\n  Suggestion: Ramp spectrum for H,He version of planet, then add metals.")
               
        if len(norm_spec_range)== 0:
            norm_spec_range = goal_spec_range

        # Build the reference spectrum() object here (rather than via load_spectrum()),
        # so it's available both to mono_runner() below (needed for its
        # write_mono_spectrum() call, including for the mono-to-mono short circuit
        # a few lines down) and for the multifrequency ramp/bounds-check/plotting
        # further below. Constructed fresh from the source file/date with no
        # windsoln-specific span applied, so it always spans the full native
        # high-resolution source range, regardless of whether the *current*
        # windsoln is mono or full.
        if self.windsoln.spec_src_file == 'scaled-solar':
            spec = spectrum(date=self.windsoln.spec_date)
        else:
            spec = spectrum(lisird=False,spectrum_file=self.windsoln.spec_src_file)
        for sps in self.windsoln.species_list:
            spec.add_species(sps)

        def format_range(spec_range,units):
            #converts bounds from given units to 'nm' and returns energy bounds for easy normalization
            spec_range = np.array(spec_range)

            if spec_range[0] > spec_range[1]:
                self._normal_print('WARNING: Spectrum range limits should be in ascending order')
                return 3
            if units == 'eV':
                E_top = spec_range[1]*const.eV #ergs
                E_bottom = spec_range[0]*const.eV
                goal_span = np.flip(const.hc/(spec_range*const.eV)/wl_norm)
            elif units == 'nm':
                E_top = const.hc/(spec_range[0]*wl_norm) #ergs
                E_bottom = const.hc/(spec_range[1]*wl_norm)
                goal_span = spec_range
            elif units == 'cm':
                E_top = const.hc/(spec_range[0]) #ergs
                E_bottom = const.hc/(spec_range[1])
                goal_span = spec_range / wl_norm
            else:
                sys.exit("Invalid units. Currently only equipped for 'cm','nm', 'eV'.")

            return goal_span, E_bottom, E_top

        def mono_runner(mono_nm):
            self._normal_print(f"Now ramping to monofrequency spectrum at {mono_nm:.2f} nm ({1239.84193/mono_nm:.2f} eV).")
            spec.write_mono_spectrum(mono_nm, self.windsoln.species_list,
                                     savefile=self.wpath+'inputs/spectrum.inp')
            self.generate_rate_coeffs()
            return self.run_wind(expedite=True,calc_postfacto=False)
        
        goal_span, E_bot_goal, E_top_goal = format_range(goal_spec_range,units)
        norm_span, E_bot_norm, E_top_norm = format_range(norm_spec_range,units)

        #If ramping monofrequency spectrum to monofrequency spectrum, skip the rest
        if self.windsoln.spec_kind.lower() == 'mono' and mono:
            mono_nm = goal_span[0]
            self._normal_print("Ramping monofrequency spectrum to monofrequency spectrum.")
            final_result = mono_runner(mono_nm)
            if final_result == 0:
                self._normal_print(f"Successfully ramped to monofrequency spectrum at {mono_nm:.2f} nm ({1239.84193/mono_nm:.2f} eV).")
                if Fnorm != 0:
                    print(f"Now ramping flux. Goal: {Fnorm} erg/s/cm2")
                    final_result = self.ramp_Ftot(Fnorm)
                    if final_result == 0:
                        print(f"Successfully ramped flux to {Fnorm} erg/s/cm2.")
                    else:
                        print(f"Failed to ramp flux to {Fnorm} erg/s/cm2.")
            else:
                self._normal_print(f"Failed to ramp to monofrequency spectrum at {mono_nm:.2f} nm ({1239.84193/mono_nm:.2f} eV).")
            if final_result == 0:
                final_result = self.converge_Ys_rmin(quiet=True)
            return final_result

        if goal_span[0] == goal_span[1]:
            mono_nm = goal_span[0]
            mono_eV = const.hc/(mono_nm*wl_norm)/const.eV
            perturb = const.hc/(mono_eV*(mono_eV+1)*const.eV) / 1e-7 #kludgy way to get delta of 1 eV in nm
            goal_span[0] -= perturb
            goal_span[1] += perturb
            norm_span[0] -= perturb
            norm_span[1] += perturb
            E_bot_goal -= perturb
            E_top_goal += perturb
            E_bot_norm -= perturb
            E_top_norm += perturb

        # `spec` was already constructed above (before the mono-to-mono short
        # circuit), so it can double as the source-bounds reference; reused here
        # for the actual multifrequency ramp.
        curr_span = self.windsoln.spec_resolved/wl_norm
        full_wl_nm = spec.data['wl']/wl_norm
        print_renorm = False
        if np.nanmin(full_wl_nm) > norm_span[0]:
            print_renorm = True
            norm_span[0] = np.nanmin(full_wl_nm)
            E_top_norm = const.hc/(norm_span[0]*wl_norm)
        if np.nanmax(full_wl_nm) < norm_span[1]:
            print_renorm = True
            norm_span[1] = np.nanmax(full_wl_nm)
            E_bot_norm = const.hc/(norm_span[1]*wl_norm)
        if np.nanmin(full_wl_nm) > goal_span[0]:
            print_renorm = True
            goal_span[0] = np.nanmin(full_wl_nm)
        if np.nanmax(full_wl_nm) < goal_span[1]:
            print_renorm = True
            goal_span[1] = np.nanmax(full_wl_nm)
        if print_renorm == True:
            self._normal_print(f"Warning: provided bounds are outside of the bounds of the loaded spectrum.\n  Norm now: [{norm_span[0]:.2f},{norm_span[1]:.2f}] nm. Goal now: [{goal_span[0]:.2f},{goal_span[1]:.2f}] nm.")
        
        if normalize == True:
            if Fnorm == 0.0:
                if (norm_span[0]<curr_span[0]) or (norm_span[1]>curr_span[1]):
                    print('When Fnorm=0.0, flux is normalized to the current value in norm_spec_range.',
                            f'\nHowever, bounds of normalization range exceed the current bounds of spectrum. (Norm: [{norm_span[0]:.2f},{norm_span[1]:.2f}]nm. Current: [{curr_span[0]:.2f},{curr_span[1]:.2f}]nm.)',
                            '\nSo, flux will be normalized to total flux in current spectrum range.')
                    norm_span[0] = max(norm_span[0],curr_span[0])
                    norm_span[1] = min(norm_span[1],curr_span[1])
                #set Fnorm to the current value in the normalization range
                E = self.windsoln.E_wl
                flux_per_bin = E*self.windsoln.Ftot*self.windsoln.wPhi_wl
                Fnorm = sum(flux_per_bin[(E<E_top_norm) & (E>E_bot_norm)])
                flux_str = f'Spectrum will be normalized such that sum(Flux[{norm_span[0]:.2f}, {norm_span[1]:.2f}]nm) = {Fnorm:.0f} ergs/s/cm2.'
                self._normal_print(flux_str)

        # if kind != self.windsoln.spec_kind:
        #     self._normal_print("Warning: Ramper sometimes has difficulty changing from 'full' to 'mono'.")
        #     self._normal_print("Consider ramping from existing monofrequency solution.")

        # `spec` was already constructed above (right after the mono-to-mono short
        # circuit) so it can double as the source-bounds reference; reused here for
        # the actual multifrequency ramp.
        self._normal_print(f'Goal: {goal_span} nm')
        spec.set_resolved(*goal_span) #
        spec.set_normalized(*goal_span) 
        spec.set_window(*goal_span,kind='full')
        spec.generate(kind='full', savefile=self.wpath+'inputs/spectrum.inp')
        self.generate_rate_coeffs()

        if self.run_wind(expedite=True,calc_postfacto=False) == 0:
            if normalize == True:
                self._raster_print(f'Ramped spectrum wavelength range, now normalizing spectrum. \n ..Fnorm = {Fnorm:.0f} ergs/s/cm2. Norm range = [{norm_span[0]:.2f},{norm_span[1]:.2f}]nm') 
                ranges = [const.hc/(norm_span[1]*wl_norm)/const.eV,
                          const.hc/(norm_span[0]*wl_norm)/const.eV]
                final_result = self.flux_norm(Fnorm,ranges,
                                   ramp=True,plot=plot,integrate_out=True,converge_bcs=False)
            else:
                final_result = 0
            #Ramp to monofrequency spectrum as last step if need be
        else:
            #If it cannot make it in one leap, ramp spectrum range
            delta = np.copy(goal_span - self.windsoln.spec_resolved/wl_norm)
            gen_fail = 0 
            last_spec = self.windsoln.spec_resolved
            while abs(sum((goal_span-self.windsoln.spec_resolved/wl_norm)/goal_span)) > 1e-3:
                avg_diff = abs(sum((goal_span-self.windsoln.spec_resolved/wl_norm)/goal_span))
                curr = self.windsoln.spec_resolved/wl_norm
                step_span = self.windsoln.spec_resolved/wl_norm + delta / 5
                if abs(sum((goal_span-step_span)/goal_span)) > avg_diff:
                    step_span = goal_span
                self._raster_print(f'  Current [{curr[0]:.1f},{curr[1]:.1f}]. Attempting [{step_span[0]:.1f},{step_span[1]:.1f}]')
                spec.set_resolved(*step_span) #
                spec.set_normalized(*step_span) 
                spec.set_window(*step_span,kind='full')
                spec.generate(kind='full', savefile=self.wpath+'inputs/spectrum.inp')
                self.generate_rate_coeffs()
                
                if np.array_equal(self.windsoln.spec_resolved,last_spec):
                    if gen_fail > 5:
                        self._normal_print("Spectrum ramping cannot proceed. Try ramping spectrum for an H,He atmosphere then add metals.")
                        return 1
                    gen_fail += 1
                    delta /= 3 
                last_spec = np.copy(self.windsoln.spec_resolved)

                fail = 1
                while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                    fail += 1
                    factor = 1/(5*2**(fail-1))
                    if fail > 10:
                        curr = self.windsoln.spec_resolved/wl_norm
                        eV = const.hc/self.windsoln.spec_resolved / const.eV
                        self._normal_print(f'Failure: Too many attempts. Final range: [{curr[0]:.2f},{curr[1]:.2f}]nm ([{eV[1]:.2f},{eV[0]:.2f}]eV).')
                        self._normal_print('          To ramp manually, see tutorial.')
                        if normalize == True:
                            self._raster_print(f'Now normalizing spectrum. \n ..Fnorm = {Fnorm:.0f} ergs/s/cm2. Norm range = [{norm_span[0]:.2f},{norm_span[1]:.2f}]nm') 
                            ranges = [const.hc/(norm_span[1]*wl_norm)/const.eV,
                                    const.hc/(norm_span[0]*wl_norm)/const.eV]
                            result =  self.flux_norm(Fnorm,ranges,
                                                ramp=True,plot=plot,integrate_out=True,converge_bcs=False)
                            curr = self.windsoln.spec_resolved/wl_norm
                            self._normal_print(f'Final Ftot at planet across [{curr[0]:.2f},{curr[1]:.2f}]nm = {self.windsoln.Ftot:.0f} ergs/s/cm2.')
                        return 1
                    curr = self.windsoln.spec_resolved/wl_norm
                    step_span = curr + delta*factor
                    if abs(sum((goal_span-step_span)/goal_span)) > avg_diff:
                        step_span = goal_span
                    self._raster_print(f'  Fail {fail}: Current [{curr[0]:.1f},{curr[1]:.1f}]. Attempting {step_span}nm')
                    spec.set_resolved(*step_span) #
                    spec.set_normalized(*step_span) 
                    spec.set_window(*step_span,kind='full')
                    spec.generate(kind='full', savefile=self.wpath+'inputs/spectrum.inp') 
                    self.generate_rate_coeffs()

            else:
                if normalize == True:
                    self._raster_print('  Ramped spectrum wavelength range, now normalizing spectrum.'+self.clear+f'  ..Fnorm = {Fnorm:.0f} ergs/s/cm2. Norm range = [{norm_span[0]:.2f},{norm_span[1]:.2f}]nm') 
                    ranges = [const.hc/(norm_span[1]*wl_norm)/const.eV,
                            const.hc/(norm_span[0]*wl_norm)/const.eV]
                    result =  self.flux_norm(Fnorm,ranges,
                                        ramp=True,plot=plot,integrate_out=True,converge_bcs=False)
                    curr = self.windsoln.spec_resolved/wl_norm
                    self._normal_print(f'Final Ftot at planet across [{curr[0]:.2e},{curr[1]:.2e}]nm = {self.windsoln.Ftot:.0f} ergs/s/cm2.')
                    final_result = result
                    # return result
                else:
                    final_result = 0
                    # return 0
        
        if (plot == True) and (mono==False):
            # `spec` (built above) now has set_normalized()/set_window() called on
            # the goal/final-step span, so spec.norm_span reflects the *new* range
            # (unlike the old self.spectrum, which was loaded once up front via
            # load_spectrum() and never updated to reflect the ramped result).
            fig, ax = plt.subplots()
            max_mk = ((spec.data_norm['wl']>=
                   min(ons[0], spec.norm_span[0]))
                  &(spec.data_norm['wl']<=
                    max(ons[1], spec.norm_span[1])))
            mk = ((spec.data_norm['wl']>=spec.norm_span[0])
                  &(spec.data_norm['wl']<=spec.norm_span[1]))

            v3 = ax.axvline(spec.norm_span[0], zorder=-2, ls='-', c='r',
                            lw=3, label='Normalized')
            ax.axvline(spec.norm_span[1], zorder=-2, ls='-', c='r', lw=3)
            # Plot old spans (reduced alpha)
            ax.axvline(ons[0], zorder=0, ls='--', c='y', lw=3, alpha=0.5)
            ax.axvline(ons[1], zorder=0, ls='--', c='y', lw=3, alpha=0.5)
            # Plot spectrum
            s0, = ax.plot(spec.data_norm['wl'][max_mk],
                         spec.data_norm['phi_wl'][max_mk], lw=1,
                         label='Spectrum')
            s1, = ax.plot(spec.data_norm['wl'][mk],
                         spec.data_norm['phi_wl_smth'][mk], lw=2,
                         label='Smoothed')
            # Plot arrows if changed
            ax2 = ax.twinx()
            ax2.get_yaxis().set_visible(False)
            compare = [[ons, spec.norm_span]]
            sc = ['y', 'm', 'r']
            oldplot = False
            lines = [s0, s1, v3]
            for i, span in enumerate(compare):
                old = span[0]
                new = span[1]
                for o_s, n_s in zip(old, new):
                    if abs(o_s-n_s)/o_s > 1e-2:
                        ax2.arrow(o_s, 0.75+0.1*i, n_s-o_s, 0, alpha=0.3,
                                  color=sc[i], width=0.015, head_width=0.05,
                                  head_length=3, length_includes_head=True)
            ax.set_yscale('log')
            ax.set_title('Spectrum ramp')
            ax.set_xlabel(r'Wavelength ($\lambda$) [nm]')
            ax.set_ylabel('Normalized spectral photon irradiance\n'
                          r'$\left(\phi_{\lambda}\right)$ [s$^{-1}$ cm$^{-2}$]')
            fig.tight_layout(pad=0.3)
            fig.subplots_adjust(bottom=0.3, top=0.9)
            labels = [l.get_label() for l in lines]
            fig.legend(lines, labels, bbox_to_anchor=(0.5, 0.0), loc='lower center',
                       ncol=3)
            plt.show()

        #As a final step, ramp to monofrequency spectrum if requested
        if mono:
            final_result = mono_runner(mono_nm)

            if final_result != 0:
                self._normal_print(f"Failed to run with monofrequency spectrum. Current range is {self.windsoln.spec_resolved[0]/wl_norm:.2f}-{self.windsoln.spec_resolved[1]/wl_norm:.2f} nm with {len(self.windsoln.E_wl)} spectral bins. Goal was {mono_nm:.2f} nm.")                
            else:
                self._normal_print(f"Successfully ramped to monofrequency spectrum at {mono_nm:.2f} nm ({1239.84193/mono_nm:.2f} eV).")

        if final_result == 0:
            final_result = self.converge_Ys_rmin(quiet=True) #new spectrum can ionize species at the base
        return final_result



    def converge_Ys_rmin(self, tol=1e-3, max_iter=5, quiet=False):
        """
        Sets the neutral fraction boundary condition at Rmin (Ys_rmin) to the local
        photoionization equilibrium for species that are ionized at the base.

        Ys_rmin defaults to 1 (fully neutral). That is right when the base is optically thick
        to everything that ionizes a species, but photons below 13.6 eV (e.g., an FUV spectrum)
        reach the base and ionize Na I, Mg I, Si I, Ca I, Fe I, C I, etc. there. Their
        ionization length at the base is then much shorter than a grid cell, and a fixed
        Ys_rmin = 1 produces an undamped point-to-point (odd-even) oscillation in Ys near the
        base, which can go negative and makes the heating/cooling rates oscillate.

        Each iteration sets Ys_rmin to a 1-2-1 average of the first three points above the base
        (the center of any oscillation) for every species whose base value is off by more than
        tol, then re-runs the relaxation. The relaxation only tolerates changes in Ys_rmin of
        about 1%, so if a run fails the step is retried at 1/4 and then 1/16 of its size, and
        doubled again after each successful run. At most 2*max_iter relaxation runs are made.
        Species that are neutral at the base are untouched, so this costs nothing (no
        relaxation run) when no species is ionized at the base.

        Called automatically by add_metals(), ramp_spectrum(), ramp_metallicity(), converge_Rmax(),
        the turn_on/off_recombo_cool() and turn_on/off_freefree_cool() functions, wherever
        converge_Ncol_sp() is run, and as the last step of polish_bcs(), since the base
        equilibrium shifts when Rmax and Ncol_sp change. It is not run after ramp_Ftot(); call it
        yourself after a large flux change if the spectrum extends below 13.6 eV.

        Args:
            tol (float, optional): Change in Ys_rmin below which a species is left alone and
                                   iteration stops. Defaults to 1e-3.
            max_iter (int, optional): Maximum number of full steps to the 1-2-1 target. Partial steps
                                      after a failed run do not count, but at most 2*max_iter runs are made in total. Defaults to 5.
            quiet (bool, optional): If True, only prints warnings. Defaults to False.

        Returns:
            int: 0 if converged (or nothing to do), 1 if the first relaxation run failed even
                 with small steps (the original boundary conditions are restored), 2 if not
                 converged (Ys_rmin is left at the last converged values), 4 if converged but
                 outward integration failed on the last run.
        """
        if getattr(self, '_in_converge_Ys_rmin', False): #run_wind's retry path can call back in
            return 0
        self._in_converge_Ys_rmin = True
        try:
            bcs_orig = list(self.windsoln.bcs_tuple)
            last = 0
            it = 0      #full steps to the 1-2-1 target
            nruns = 0   #all relaxation runs, including partial steps
            frac = 1.0  #fraction of the step to the target attempted
            stepped = False
            while it < max_iter:
                s = self.windsoln.soln
                species = self.windsoln.species_list_unspaced
                Ys_rmin = np.array(self.windsoln.Ys_rmin, dtype=float)
                Ys_base = np.array([0.25*s['Ys_'+sp].iloc[1] + 0.5*s['Ys_'+sp].iloc[2]
                                    + 0.25*s['Ys_'+sp].iloc[3] for sp in species])
                update = np.abs(Ys_base - Ys_rmin) > tol
                if not update.any():
                    if stepped and (not quiet):
                        self._normal_print("Neutral fraction set self-consistently to base photoionization equilibrium: "
                                           + ", ".join(f"{sp} {y:.4g}" for sp, y in
                                                       zip(species, self.windsoln.Ys_rmin) if y < 1))
                    return last
                goal_Ys = np.where(update, np.clip(Ys_base, 1e-6, 1.0), Ys_rmin)
                #The relaxation only tolerates small jumps in Ys_rmin (~1% from a converged solution),
                #so on failure retry with a quarter of the step; after a success, double it again
                while True:
                    bcs = list(self.windsoln.bcs_tuple)
                    bcs[4] = Ys_rmin + frac*(goal_Ys - Ys_rmin)
                    self.inputs.write_bcs(*bcs)
                    last = self.run_wind(calc_postfacto=False)
                    nruns += 1
                    if last in (0, 4): #4: relaxation converged, only outward integration failed
                        break
                    frac /= 4
                    if frac < 1/16: #at most two retries per step (each failed run costs up to ITMAX iterations)
                        if stepped: #keep the partial progress; files match the last converged solution
                            self.inputs.write_bcs(*self.windsoln.bcs_tuple)
                            self._normal_print("WARNING: converge_Ys_rmin(): relaxation failed before Ys_rmin reached "
                                               "base photoionization equilibrium; Ys_rmin left at last converged values.")
                            return 2
                        self.inputs.write_bcs(*bcs_orig)
                        self._normal_print("WARNING: converge_Ys_rmin(): relaxation failed while setting "
                                           "Ys_rmin; original boundary conditions restored.")
                        return 1
                    if not quiet:
                        self._raster_print(f"  ..Ys_rmin step failed. Trying {frac:.3g} of the step.")
                stepped = True
                if frac == 1.0:
                    it += 1
                frac = min(1.0, 2*frac)
                if nruns >= 2*max_iter:
                    break
            self._normal_print(f"WARNING: converge_Ys_rmin(): Ys_rmin not converged to {tol} "
                               f"after {nruns} relaxation runs.")
            return 2
        finally:
            self._in_converge_Ys_rmin = False

    def ramp_to_user_spectrum(self,spectrum_filename,species_list=[],
                              updated_Ftot=0.0,norm_spec_range=[],goal_spec_range=[],
                              units='eV',normalize=True,plot=True,ramp_range=True,
                              hires_savgol_window=None):
        '''Ramping stellar spectrum wavelength/energy range to new wavelength/energy range.
        
        Args:
            spectrum_filename (str): Name of the formatted spectrum file saved in wind_ae/spectra/.
            species_list (list of str, optional): Species list for spectrum binning. Defaults to [].
            updated_Ftot (float, optional): Summed flux over norm_spec_range in ergs/s/cm² at planet's semimajor axis. Defaults to 0.0.
            norm_spec_range (list or array, optional): Desired range over which to normalize, in units of 'units'. Defaults to [].
            goal_spec_range (list or array, optional): Custom upper and lower limits of spectrum, in units of 'units'. Defaults to [].
            units (str, optional): Units for range values ('eV', 'cm', 'nm'). Defaults to 'eV'.
            normalize (bool, optional): If True, flux in new range will be normalized to Fnorm in norm_spec_range. Defaults to True.
            plot (bool, optional): If True, plot the spectrum. Defaults to False.
            ramp_range (bool, optional): If False, will not ramp wavelength range of spectrum or the total integrated flux. Defaults to True.
            hires_savgol_window (int, optional): Window length for Savitzky-Golay smoothing if user spectrum has >10,000 bins. Must be odd. Defaults to 501 (Higher = more smoothing).
                Once you have identified an appropriate value, it will be automatically saved to the wind_ae/spectra/spectrum_filename for future loads of that spectrum.

        Returns:
            None
        '''
        #generating a smoothed and binned version of the user-input code
        wl_norm=1e-7
        if hires_savgol_window is not None:
            if hires_savgol_window%2==0: #must be odd
                hires_savgol_window+=1
                
            f = open(self.path+'spectra/'+spectrum_filename,'r')
            h = f.readlines()
            h[2] = '%d\n' %hires_savgol_window
            f.close()
            g = open(self.path+'spectra/'+spectrum_filename,'w')
            g.writelines(h)
            g.close()
        
        spec = spectrum(lisird=False,spectrum_file=spectrum_filename,
                        wl_norm=wl_norm,print_warning=True)
        
        if len(species_list) == 0:
            species_list = self.windsoln.species_list
        spaced_list = McAtom.formatting_species_list(species_list)
        unspaced_list = [sp.replace(' ','') for sp in spaced_list]
        for species in unspaced_list: 
            spec.add_species(species)
        #ramp first to same range as existing solution for interpolation 
        spec.set_resolved(*self.windsoln.spec_resolved/wl_norm) 
        spec.set_normalized(*self.windsoln.spec_normalized/wl_norm) 
        spec.set_window(*self.windsoln.spec_window/wl_norm,kind='full')
        spec.generate(kind='full', savefile=self.wpath+'inputs/goal_spectrum.inp')
        spec.generate(kind='full', savefile=self.wpath+'inputs/spectrum.inp')
        self.generate_rate_coeffs()
        
        old_E = self.windsoln.sim_spectrum['E']
        old_wPhi = self.windsoln.sim_spectrum['wPhi']
        
        self.inputs.write_flags(*self.windsoln.flags_tuple,
                                integrate_out=False)
        if self.run_wind() != 0:
            new = np.genfromtxt(self.wpath+'inputs/goal_spectrum.inp',
                                delimiter=',',skip_header=10)


            start_wPhi = si.Akima1DInterpolator(np.flip(old_E),
                                                np.flip(self.windsoln.sim_spectrum['wPhi']))
            goal_wPhi = si.Akima1DInterpolator(np.flip(new[:,0]),np.flip(new[:,1]))
            wPhi = goal_wPhi(old_E)
            wPhi[0] = wPhi[1] #deals with edge errors
            wPhi[-1] = wPhi[-2]

            percent=1
            delta_wPhi = np.copy((goal_wPhi(old_E) - self.windsoln.sim_spectrum['wPhi']))
            step_wPhi = np.array(self.windsoln.sim_spectrum['wPhi'] + delta_wPhi*percent)
            step_wPhi[0] = step_wPhi[1] #deals with errors at edges
            step_wPhi[-1] = step_wPhi[-2]

            self.inputs.write_spectrum(*self.windsoln.spectrum_tuple[:3],
                                      spectrum_filename,
                                      *self.windsoln.spectrum_tuple[4:10],
                                      step_wPhi,
                                      *self.windsoln.spectrum_tuple[11:])
            self.inputs.write_flags(*self.windsoln.flags_tuple,
                                    integrate_out=False)
            result = self.run_wind()

            avg = abs(np.average((wPhi - self.windsoln.sim_spectrum['wPhi'])))
            try:
                while abs(np.average((wPhi - self.windsoln.sim_spectrum['wPhi'])/self.windsoln.sim_spectrum['wPhi']))>1e-5:
                    spec.generate(kind='full', savefile=self.wpath+'inputs/spectrum.inp')
                    self.generate_rate_coeffs()
                    if self.run_wind() != 0:
                        fail = 0
                        percent = 0.1

                        current_wPhi = np.copy(self.windsoln.sim_spectrum['wPhi'])
                        step_wPhi = np.array(current_wPhi+delta_wPhi*(percent))
                        #if next step is larger than the remainder, set step to goal
                        if avg < abs(np.average(delta_wPhi*percent)):
                            step_wPhi = wPhi
                        if plot == False:
                            self._raster_print(f"  ..Trying a {percent*100:.0f}% step")
                        step_wPhi[0] = step_wPhi[1]
                        step_wPhi[-1] = step_wPhi[-2]
                        self.inputs.write_spectrum(*self.windsoln.spectrum_tuple[:3],
                                                  spectrum_filename,
                                                  *self.windsoln.spectrum_tuple[4:10],
                                                  step_wPhi,
                                                  *self.windsoln.spectrum_tuple[11:]) 
                        self.inputs.write_flags(*self.windsoln.flags_tuple,
                                                integrate_out=False)
                        while self.run_wind(expedite=True,calc_postfacto=False) != 0:
                            fail+=1
                            self._raster_print(f"  Fail {fail:d}: delta = {percent/(fail+1):.3f}")
                            step_wPhi = np.array(current_wPhi+delta_wPhi*(percent/(fail+1)))
                            step_wPhi[0] = step_wPhi[1]
                            step_wPhi[-1] = step_wPhi[-2]
                            self.inputs.write_spectrum(*self.windsoln.spectrum_tuple[:3],
                                                      spectrum_filename,
                                                      *self.windsoln.spectrum_tuple[4:10],
                                                      step_wPhi,
                                                      *self.windsoln.spectrum_tuple[11:]) 
                            self.inputs.write_flags(*self.windsoln.flags_tuple,
                                                    integrate_out=False)
                            if fail > 10:
                                self._normal_print("Failed to ramp to new stellar spectrum.")
                                return 1

                        self.converge_Ncol_sp(expedite=True,quiet=True)
                        self.converge_Ys_rmin(quiet=True)
                        self.converge_mol_atomic_transition()
                        self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=False)

                        avg = abs(np.average((wPhi - self.windsoln.sim_spectrum['wPhi'])))
                        if plot == True:
                            plt.clf()
                            plt.plot(const.hc/old_E/1e-7,start_wPhi(old_E),label='Original')
                            plt.plot(const.hc/old_E/1e-7,wPhi,label='Goal')
                            plt.plot(const.hc/old_E/1e-7,self.windsoln.sim_spectrum['wPhi'],
                                         label='Current',ls='--')
                            plt.xlabel('Wavelength (nm)')
                            plt.ylabel('Photon Density')
                            plt.legend()
                            plt.yscale('log')
                            plt.title(f" Success! Average difference now {avg:.2e}")
                            display.display(plt.gcf())
                            display.clear_output(wait=True)
                        else:
                            self._raster_print(f" Success! Average difference now {avg:.2e}")
            except ValueError:
                self._normal_print(f"Succeeded in full jump to {spectrum_filename}")
        self._normal_print("*** REMINDER: Goal spectrum (orange) oversmoothed? Lower the hires_savgol_window value. ***")
        self._normal_print("              (Note: lower values will take longer to run).")


        #Ramping to desired spectral range and flux
        self.converge_Ncol_sp(expedite=True,quiet=True)
        self.converge_Ys_rmin(quiet=True)
        self.converge_mol_atomic_transition()
        self._normal_print(f'\nSuccess ramping to {spectrum_filename} spectrum shape!')
        if plot == True:
            plt.plot(const.hc/old_E/1e-7,old_wPhi,label='Original')
            plt.plot(const.hc/self.windsoln.sim_spectrum['E']/1e-7,self.windsoln.sim_spectrum['wPhi'],
                         label='Current')
            plt.xlabel('Wavelength (nm)')
            plt.ylabel(r'Photon Density at 1 au')
            plt.legend()
            plt.yscale('log')
            plt.show()

        if self.windsoln.spec_src_file != spectrum_filename:
            self._normal_print(f"Failed to ramp to {spectrum_filename}: "
                            f"spectrum is still {self.windsoln.spec_src_file}.")
            return 1

        if ramp_range==True:
            self._normal_print('     Now ramping flux and spectral range.')
            # Previously called self.load_spectrum() here purely to fetch its
            # wl_norm attribute, which is always the same constant (wl_norm=1e-7)
            # already defined at the top of this function; load_spectrum() also
            # errors out for a monofrequency windsoln (see ramp_spectrum() above),
            # so it's dropped here too.
            if len(goal_spec_range) == 0:
                span_nm = np.array(self.windsoln.spec_resolved/wl_norm)
                if units == 'eV':
                    goal_spec_range = np.sort(const.hc/(span_nm*wl_norm)/const.eV)
                elif units == 'cm':
                    goal_spec_range = span_nm*wl_norm
                else:
                    goal_spec_range = span_nm
            if updated_Ftot == 0:
                f = open(self.path+"spectra/"+spectrum_filename,"r")
                updated_Ftot = float(f.readlines()[1])/(self.windsoln.semimajor/const.au)**2
                f.close()
                norm_nm = np.array([12.4, 91.1])            # 13.6-100 eV, written in nm
                if units == 'eV':
                    norm_spec_range = np.sort(const.hc/(norm_nm*wl_norm)/const.eV)
                elif units == 'cm':
                    norm_spec_range = norm_nm*wl_norm
                else:
                    norm_spec_range = norm_nm
            # if len(goal_spec_range) == 0:
            #     goal_spec_range = self.windsoln.spec_resolved/wl_norm
            #     units = 'nm'
            # if updated_Ftot == 0:
            #     f = open(self.path+"spectra/"+spectrum_filename,"r")
            #     updated_Ftot = float(f.readlines()[1])/(self.windsoln.semimajor/const.au)**2 #this line in the saved spectrum file contains the 13.6-100 eV (12.4,91.1 nm below) flux at 1 au.
            #     norm_spec_range = np.array([12.4,91.1]) #nm, converted below to the units of goal_spec_range
            #     if units == 'eV':
            #         norm_spec_range = const.hc/(norm_spec_range[::-1]*1e-7)/const.eV
            #     elif units == 'cm':
            #         norm_spec_range = norm_spec_range*1e-7
            #     f.close()
            #Ramping the spectrum range and flux in normalized range
            result = self.ramp_spectrum(updated_Ftot,norm_spec_range,
                                        goal_spec_range,units,normalize,
                                        plot=plot)
            if (result == 0) or (result==4):
                self._normal_print("Success! Ramped to user-input stellar spectrum "+spectrum_filename)
                return 0
            else:
                self._normal_print("Ramped successfully to user-input spectrum, but ramping spectral range and/or flux was not successful.")
                return 2
        else:
            return 0

        
        
    def format_user_spectrum(self,wl,flux_1au,wl_units='cm',spectrum_name='',
                            comment='',overwrite=False):
        """
        Users may import a custom spectrum. This function formats the spectrum to be readable by the code.

        Args:
            wl (list or array): Wavelengths.
            flux_1au (list or array): Flux per wavelength bin at 1 AU from star in ergs/s/cm2. To scale from Earth, multiply by (distance to star in au / 1 au)^2. Not flux density (to convert from flux density, multiply by delta(wl)).
            wl_units (str, optional): Units for wavelength. Options are 'cm', 'nm', 'm', 'A' (angstroms). Defaults to 'cm'.
            spectrum_name (str, optional): Name of file. Will be saved in solution spectrum. Defaults to ''.
            comment (str, optional): Any comments (name of spectrum and other info). No need to add newline character. Defaults to ''.
            overwrite (bool, optional): If True, overwrites existing file of same name. Defaults to False.

        Returns:
            None
        """
        spectrum_name = spectrum_name.replace(' ','_')
        wl = np.array(wl)
        flux_1au = np.array(flux_1au)

        if len(wl) != len(flux_1au):
            self._normal_print("Wavelength and flux at 1 au arrays must be same length.")
            return    

        file = self.path+'spectra/'+spectrum_name

        if (exists(file)==True) and (overwrite == False):
            self._normal_print("To overwrite existing file, set overwrite=True.")
            return

        g = open(file,'w')
#         if len(comment) > 0:
        g.write('#'+comment+'\n')

        if wl_units == 'm':
            wl_cm = wl*1e2
        elif wl_units == 'nm':
            wl_cm = wl*1e-7
        elif wl_units == 'A':
            wl_cm = wl*1e-8
        elif wl_units == 'cm':
            wl_cm = wl
        else:
            self._normal_print("Invalid units: Options = 'A','nm','cm',or 'm'.")
            return
        if np.median(flux_1au) < 1e-8:
            self._normal_print("WARNING: Flux at 1 au from star should be in units of ergs/s/cm2 (check that your input is not the flux at Earth).")
            
        if wl_cm[-1] > 1e-4:
            self._normal_print(f"WARNING: Double check - Input wavelength array might not be in units of {wl_units:s}.")
        
        total_EUV_flux = sum(flux_1au[(wl_cm>min(np.max(wl_cm),1.24e-6))&(wl_cm<max(np.min(wl_cm),9.11e-6))]) #13.6-100 eV, as in ramp_to_user_spectrum
        g.write('%.5f\n'%total_EUV_flux)
        g.write('0\n')
        
        #Converting to ergs/s/cm2/cm flux density
        delta_lam = np.diff(wl_cm,prepend=wl_cm[0]-(wl_cm[1]-wl_cm[0]))
        flux_dens_1au = flux_1au/delta_lam
        
        df = pd.DataFrame(np.column_stack((
            wl_cm,
            flux_dens_1au,
            np.zeros_like(wl_cm),
            const.c/wl_cm,
            flux_dens_1au*wl_cm**2/const.c,
        )), columns=['wl','F_wl','unc','nu','F_nu'])

        df.to_csv(g, header=True, index=False)
        g.close()

        self._normal_print('Spectrum saved in Wind-AE readable format at '+file)

        return
    
    #Assorted helpful functions 
    def energy_plot(self, ax=None, alpha=1, plot_dom_lines=True, N_top_lines=2,legend=True):
        """ Plots energy balance terms used in the energy equation (Broome et al. 2025)

        Args: 
            windsoln: The wind solution object containing the simulation data. ("sim.windsoln")
            ax: The axis to plot on (default is 0, which creates a new figure)
            alpha: Transparency level for the plot lines (default is 0.8). 
                    Useful when overplotting multiple on same axes
            plot_dom_lines: If True, plots the N_top_lines dominant cooling lines at each of 10 sample radii (default is True)
            N_top_lines: (default 2) plots the top two lines at each of the 10 sample radii
            legend: If True, display the legend (default is True)

        Returns:
            None
        """
        energy_plot(self.windsoln, ax, alpha, plot_dom_lines, N_top_lines,
                legend)
        return
    
    def six_panel_plot(self,Mdot_legend=True,c='k',ls='-',label='',label_dim=[0,1.3,2],
                        ion_label=True,ax=None): 
        '''
        Plots density (g/cm3), temperature (K), velocity (10 km/s), ionization fraction, column density (g/cm2), and number density (1/cm2), as a function of r (Rp).
            
        Args:
            Mdot_legend - Bool; if True, put Mdot in legend of plot. Else, just prints.
            c - str; line color 
            ls - str; line style
            label - str; line label 
            label_dim - list; default=[0,1.3,2]. Location of label and ncols [x,y,ncols]. 
            ion_label - Bool; if True, include ionization fraction in the plot (default is True)
            ax - matplotlib axis obj; default is None. If None, a new figure will be created.
        Returns:
            ax - axes object (if ax=None)
            
        Example:
            ax1 = SixPlot(sim1.windsoln, first_plotted=True)
            SixPlot(sim2.windsoln, ax=ax1)
            SixPlot(sim3.windsoln, ax=ax1)
        '''
        six_panel_plot(self.windsoln,Mdot_legend,c,ls,label,label_dim,
                        ion_label,ax)
        return
    
    def quick_plot(self, Mdot_legend=True, c='k', ls='-', label='',label_dim=[0,1.3,2],
                ion_label=True, ax=0): 
        """
        Produces a velocity, density, temperature, and neutral fraction plot from intermediate solutions while ramping. For a more aesthetic four-panel plot use `quickplot()`.

        Args:
            windsoln: windsoln object to be plotted.
            ax (np.ndarray): The ax array on which plots are placed (must have shape = (2,2)).
            ax_Ys (matplotlib.axes.Axes, optional): Axis for plotting ionization fraction. Defaults to None.
            label (str, optional): Label to be added to ax[0][0]. Defaults to None.
            alpha (float, optional): Alpha of lines plotted. Defaults to 0.8.
            pvar (list of lists of str, optional): Variables to plot. Defaults to [['v','rho'],['T','Ys_HI']].
            norm (list of lists of floats, optional): Values to norm (divide) pvars with. Defaults to [[1e5,1e0],[1e0,1e0]].
            radius_prefix (str, optional): SI prefix for x-axis (None defaults to units of Rp). Defaults to None.
            sub_sonic (bool, optional): Only plot sub-sonic region. Defaults to False.
            past_rmin (bool, optional): Only plot past Rmin region. Defaults to False.
            sonic_vert (bool, optional): Add vertical line at sonic point. Defaults to True.

        Returns:
            None
        """
        quick_plot(self.windsoln,Mdot_legend,c,ls,label,label_dim,
                        ion_label,ax)
        return

    def integrate_out(self, quiet=False):
        '''Forces solution to integrate out past sonic point to the Rmax. May not preserve self-consistency of per-species column density at sonic point (Ncol_sp) as it may be necessary to raise Ncol_sp in order to integrate outwards.
        By default Rmax is set to currently-computed R_cori, but can be manually set Rmax to desired value via:
        Example:
            sim.inputs.write_planet_params(sim.windsoln.Rmin,Rmax,*sim.windsoln.bcs_tuple[2:])
            sim.run_wind()

        Args:
            quiet (bool, optional): If True, suppress output messages.
        Returns:
            int: 0 if successful (including when Ncol_sp had to be raised), 1 if relaxation error, 4 if outward integration still fails after raising Ncol_sp x64
        '''
        self.inputs.write_flags(*self.windsoln.flags_tuple,integrate_out=True)
        result = self.run_wind()
        if result==4:
            factor = 2
            self._raster_print(f"  Raising Ncol_sp x{factor:d} to allow outward integration to the currently computed R_cori.")
            result = self.raise_Ncol_sp(by_factor=2) #raise_Ncol_sp runs the relaxation code
            while result==4:
                factor*=2 #each call multiplies the current Ncol_sp by 2
                if factor > 64:
                    if not quiet:
                        self._normal_print(f"Failed to integrate outwards even after raising Ncol_sp x{factor//2:d}.")
                    return 4
                self._raster_print(f"  Raising Ncol_sp x{factor:d} to allow outward integration to the currently computed R_cori.")
                result = self.raise_Ncol_sp(by_factor=2)
            if result != 0:
                if not quiet:
                    self._normal_print("Relaxation Error")
                return 1
            if not quiet:
                self._normal_print(f"Success! Ncol_sp raised x{factor:d} from self consistent value to allow outward integration")
            return 0
        elif result==1:
            if not quiet:
                self._normal_print("Relaxation Error")
            return 1
        elif result == 0:
            if not quiet:
                self._normal_print("Success! Integrated outwards.")
            return 0
        
        
    def _make_string_from_scinum(self, x):
        exp = np.log10(x)
        base = x/(10**math.floor(exp))
        if base != int(base):
            return int(x), 0
        base = int(base)
        exp = int(np.log10(x/base))
        return base, exp

    def conference_mode(self, planet_params,closest_spectrum,norm_range,polish,save_path):
        ''' Conference mode is intended to be run for quick sanity checking (not peer-reviewed publications) with the assistance of an LLM generating the prompt stored in Notebooks/Conference_Mode.ipynb. It can also be run without the assistance of an LLM. Conference mode is designed to return quick results while sitting in a conference talk hearing about a planet.  
        Else failure branches are relatively untested as of 12/2026, so please report errors as you find them.
        Note: Solutions in the saves/starting_solutions/ folder extend down to 7.65 eV (the ionization energy of Mg) and many of the non solar spectra do not go down that far into the FUV. This function internally handles the range ramping and flux normalization.  
        E.g., if Fxuv is 1000 ergs/s/cm2 over the norm_range [13.6,2000 eV] and the loaded spectrum covers [10.6,3000 eV], then this function will normalize the total integrated flux as appropriate so that the flux between [13.6, 2000 eV] is still 1000 ergs/s/cm2.

        Args:
            planet (tup): A tuple of planet parameters in cgs (Mp, Rp, Mstar, semimajor, Ftot, Lstar, name); unlike traditional Wind-AE planet tuple, here the name string is required.
            norm_range (list): Wavelength range to over which the flux input into planet_params is normalized. 
            closest_spectrum (str or None): The closest in stellar type / activity level, etc. of the XUV spectra packed with Wind-AE. To skip ramping spectrum, set closest_spectrum=None.
            polish (bool): Polishing the solution to self consistency can occasionally be costly, so switch this off for maximum speed.

        Returns:
            None
         '''
        if type(planet_params[-1]) is not str:
            print("Error: Planet name is required for conference mode.")
            return 
        planet_name = planet_params[-1].replace(' ','_')
        F_XUV = planet_params[4]
        XUV_range = norm_range
        Ftot = self.flux_norm(F_XUV, XUV_range)
        planet_params[4] = Ftot  #gets the total integrated flux over the loaded spectrum's range so F_XUV matches
        run_wind_result = self.run_wind() 
        if run_wind_result == 1:
            print("The selected starting solution is too far out of date and did not converge with this version of Wind-AE. Please select another before proceeding. Solutions in: saves/starting_solutions/ should always be up to date.")
            return None
        else:
            if self.ramp_to(system(*planet_params)) == 0:
                self.save_planet(save_path+f'{planet_name}_solar_spectrum.csv',polish=polish,overwrite=True)
                if closest_spectrum is not None:
                    #by excluding goal_spec_range this will match the range in the original solution as closely as possible (though many user specsdo not extend down )
                    if self.ramp_to_user_spectrum(closest_spectrum, updated_Ftot=F_XUV, norm_spec_range=XUV_range, plot=False)==0:
                        self.save_planet(save_path+f'{planet_name}_{closest_spectrum}_spectrum.csv',polish=polish,overwrite=True)
                    else:
                        print(f"Succesfullly ramped to {planet_name} planetary parameters, but failed to ramp to spectrum to the closest stellar type ({closest_spectrum}).\n")
                print('\n'+"="*29)
                print("========== Summary ==========")
                # print("Summary")
                print("="*29)
                print('Mass loss rate (g/s):                 %.2e' %self.windsoln.Mdot)
                print('Approx. wind launch radius, R_XUV:    %.2f Rp (%.2e cm)' %(self.windsoln.R_XUV,self.windsoln.R_XUV*self.windsoln.Rp))
                print('Sonic point:                          %.2f Rp (%.2e cm)' %(self.windsoln.R_sp, self.windsoln.R_sp*self.windsoln.Rp))
                window_eV = const.hc/self.windsoln.spec_window/const.eV
                print('Flux absorbed in wind:                %.0f ergs/s/cm2 (total = %.0f ergs/s/cm2 over [%.1f,%.0f]eV)' %(self.windsoln.F_absorbed, self.windsoln.Ftot, window_eV[1], window_eV[0]))
                print('Efficiency:                           %.2f' %self.windsoln.eff)
            else:
                print(f"Failed to ramp directly to {planet_name}. \n  Options: \n    (1) Choose a closer starting solution. \n    (2) Ramp variables in a different order using the consistuent functions of `ramp_to`: `ramp_Ftot`, `ramp_star`, `ramp_grav`")
            return  #returns even if fails to converge so users can see what it is getting stuck on.
import sys, os
import numpy as np
import pandas as pd
from scipy.interpolate import Akima1DInterpolator

from wind_ae.McAstro.utils import constants as const

_Zelem = {'H':1, 'He':2, 'Li':3, 'Be':4, 'B':5, 'C':6, 'N':7,
              'O':8, 'F':9,'Ne':10, 'Na':11, 'Mg':12, 'Al':13,
              'Si':14, 'S':16, 'Ar':18, 'Ca':20, 'Fe':26}

filed = os.path.dirname(os.path.abspath(__file__))
_Verner = pd.read_csv(filed+'/Verner.csv', comment='#')
_atomic_masses = pd.read_csv(filed+'/atomic_masses.csv', comment='#')


def _load_phfit(path):
    '''
    Reads phfit.dat (as distributed with CLOUDY): Verner & Yakovlev (1995) fits for
    every shell (1s,2s,2p,3s,3p,3d,4s) and Verner et al. (1996) valence-shell fits,
    for all ions of Z <= 30. See the header of phfit.dat for the format.
    '''
    lines = [l for l in open(path).read().split('\n')[1:] if l.strip() and not l.startswith('#')]
    l_shell = np.array(lines[0].split(), dtype=int) #orbital angular momentum of each shell
    ninn = np.array(lines[1].split(), dtype=int)    #innermost shell index for the 1996 valence fit, by Ne
    ntot = np.array(lines[2].split(), dtype=int)    #outermost (valence) shell index, by Ne
    ph1 = np.zeros((7, 30, 30, 6)) #[shell, Ne-1, Z-1]: E_th, E_0, sigma_0, y_a, P, y_w (1995)
    ph2 = np.zeros((30, 30, 7))    #[Ne-1, Z-1]: E_0, sigma_0, y_a, P, y_w, y_0, y_1 (1996)
    section = 1
    for l in lines[3:]:
        v = l.split()
        if v[0] == '-1':
            section += 1
            continue
        if section == 1:
            ph1[int(v[0]), int(v[1]), int(v[2])] = [float(x) for x in v[3:9]]
        elif section == 2:
            ph2[int(v[0]), int(v[1])] = [float(x) for x in v[2:9]]
    return l_shell, ninn, ntot, ph1, ph2

_l_shell, _ninn, _ntot, _ph1, _ph2 = _load_phfit(filed+'/phfit.dat')


def _phfit_shells(Z, Ne):
    '''
    Shell bookkeeping of phfit2 (Verner et al. 1996, phfit2.f) for an ion with
    atomic number Z and Ne electrons. Returns (nout, nint, einn): the valence
    shell, the innermost shell covered by the 1996 valence fit (1-based) and the
    energy (eV) of the first inner-shell jump.
    '''
    nout = _ntot[Ne-1]
    if (Z == Ne) and (Z > 18):
        nout = 7
    if (Z == Ne+1) and (Z in (20, 21, 22, 25, 26)):
        nout = 7
    nint = _ninn[Ne-1]
    if (Z in (15, 17, 19)) or ((Z > 20) and (Z != 26)):
        einn = 0.0
    elif Ne < 3:
        einn = 1e30
    else:
        einn = _ph1[nint-1, Ne-1, Z-1, 0]
    return nout, nint, einn


def phfit_cross_section(Z, Ne, E):
    '''
    Total photoionization cross section (Mb), summed over all shells, following
    phfit2 (Verner et al. 1996): Verner & Yakovlev (1995) shell fits above the
    first inner-shell jump, Verner et al. (1996) valence fit below it.
    E in eV (scalar or array).
    '''
    E = np.asarray(E, dtype=float)
    sigma = np.zeros_like(E)
    nout, nint, einn = _phfit_shells(Z, Ne)
    for shell in range(1, nout+1):
        E_th, E_0, sig_0, y_a, P, y_w = _ph1[shell-1, Ne-1, Z-1]
        if E_th == 0:
            continue
        above = (E >= E_th)
        if (shell < nout) and (shell > nint):
            above &= (E >= einn) #outer subshells only appear separately above the inner-shell jump
        use_1995 = (shell <= nint) | (E >= einn)
        # Verner & Yakovlev (1995), eq. 1
        y = E/E_0
        s_1995 = (sig_0*((y-1)**2+y_w**2) * y**(0.5*P-5.5-_l_shell[shell-1])
                  * (1+np.sqrt(y/y_a))**(-P))
        # Verner et al. (1996), eq. 1 (valence shell below the inner-shell jump)
        E_0v, sig_0v, y_av, Pv, y_wv, y_0v, y_1v = _ph2[Ne-1, Z-1]
        x = E/E_0v - y_0v
        z = np.sqrt(x**2+y_1v**2)
        s_1996 = (sig_0v*((x-1)**2+y_wv**2) * z**(0.5*Pv-5.5)
                  * (1+np.sqrt(z/y_av))**(-Pv))
        sigma += np.where(above, np.where(use_1995, s_1995, s_1996), 0.0)
    return sigma


def inner_shell_edges(Z, Ne):
    '''
    Ionization thresholds (eV) of the inner shells (e.g., K = 1s, L = 2s/2p) of an
    ion, from Verner & Yakovlev (1995). Empty for H- and He-like ions, whose
    valence shell is the K shell.
    '''
    if Ne < 3:
        return []
    nout, nint, einn = _phfit_shells(Z, Ne)
    return sorted({_ph1[shell-1, Ne-1, Z-1, 0] for shell in range(1, nint+1)
                   if _ph1[shell-1, Ne-1, Z-1, 0] > 0})

def roman_to_arabic(roman):
    numerals = {'M':1000, 'D':500, 'C':100, 'L':50, 'X':10, 'V':5, 'I':1}
    arabic = 0
    last_value = 0
    for value in (numerals[c] for c in reversed(roman.upper())):
        arabic += (value, -value)[value < last_value]
        last_value = value
    return arabic


def arabic_to_roman(arabic):
    numerals = [(1000, 'M'), (900, 'CM'), (500, 'D'), (400, 'CD'),
                (100, 'C'), (90, 'XC'), (50, 'L'), (40, 'XL'),
                (10, 'X'), (9, 'IX'), (5, 'V'), (4, 'IV'),
                (1, 'I')]
    roman = ''
    for (n, s) in numerals:
        (q, arabic) = divmod(arabic, n)
        roman += s*q
    return roman


def spectroscopy_to_atomic_notation(name):
    spect = name.split()
    try:
        Z = _Zelem[spect[0]]
    except KeyError:
        print("Error: {:s} is not in Verner's atomic list.".format(spect[0]))
        return -1, -1
    Ne = Z - (roman_to_arabic(spect[1])-1)
    if Ne < 0:
        print('Spectrscopic species does not exist, '
              'max ionized state for {:s} is {:s}.',
              spect[0], arabic_to_roman(Z+1))
        return -1, -1
    return Z, Ne


def formatting_species_list(species_list): #Added 4/1/2021 - MIB
    '''Converts list of species from any format to "Z Roman" format (e.g. "H I")'''
    for s in range(len(species_list)):
        name = species_list[s]
        if str.isupper(name[0]) == False:
            name = str.upper(name[0])+name[1:]
        while " " not in name:
            if (name[:2])[-1] in ['M', 'D', 'C', 'L', 'X', 'V', 'I','0','1','2','3','4','5','6','7','8','9']:
                name = name[0]+' '+name[1:]
            else:
                name = name[:2]+' '+name[2:]
        else:
            element = str((name.split())[0])
            if len(element)>1:
                element = element[0]+element[1].lower() 
            ion_num = (name.split())[1]
            if str(ion_num[-1]) not in ['M', 'D', 'C', 'L', 'X', 'V', 'I']:
                roman = arabic_to_roman(int(ion_num))
                species_list[s] = element+' '+str(roman) 
            else:
                species_list[s] = name
    return species_list


class atomic_species:
    def __init__(self, name, A=None):
        """
        Arguments:
            name: spectroscopic_name
        """
        self.name = name
        self.Z, self.Ne = spectroscopy_to_atomic_notation(name)
        # print(self.Z, self.Ne)
        self.verner_data = None
        if self.Ne > 0:
            self.verner_data  = {
                var : val for (var, val) in
                zip(_Verner.columns, _Verner[(_Verner['Z']==self.Z)
                                             &(_Verner['Ne']==self.Ne)]
                    .values[0])
            }
        # Inner-shell (K, L, ...) thresholds in eV, and the K-shell (1s) threshold (None if no inner K shell)
        self.inner_edges = inner_shell_edges(self.Z, self.Ne)
        self.kshell_E = self.inner_edges[0] if len(self.inner_edges) > 0 else None
        if A is None:
            if self.Z == 1:
                self.A = 1
            else:
                self.A = 2*self.Z
        self.ion_pot = self.verner_data['E_th']*const.eV
        E_arr = np.linspace(self.verner_data['E_th'], self.verner_data['E_max'],
                            10000)
        wl_arr = np.linspace(const.hc/(self.verner_data['E_max']*const.eV),
                             const.hc/(self.verner_data['E_th']*const.eV),
                             10000)
        self.sigma = Akima1DInterpolator(E_arr, self.cross_section(E_arr ))
        self.sigma_wl = (
            Akima1DInterpolator(wl_arr,
                                self.cross_section(const.hc/(wl_arr*const.eV)))
        )
        self.atomic_data = _atomic_masses.loc[(_atomic_masses['Z']==self.Z)
                                              &(_atomic_masses['A']==self.A)]
        if len(self.atomic_data['mass']) == 0: #if no A = 2*Z slot exists in table
            rows = _atomic_masses.loc[(_atomic_masses['Z']==self.Z)]
            idx = (rows['A'] - self.A).abs().idxmin()
            row = rows.loc[idx]
            self.mass = row['mass']*const.Da
        else:
            self.mass = self.atomic_data['mass'].values[0]*const.Da


    def sigma_find_E(self, sigma):
        E_arr = np.linspace(self.verner_data['E_th'], self.verner_data['E_max'],
                            10000)
        return Akima1DInterpolator(E_arr, self.sigma(E_arr)-sigma).roots()


    def cross_section(self, E, units='cm^2', valid_range=True):
        if self.verner_data is None:
            print('No Verner data due to faulty atomic_species.\n'
                  '  Try initializing.')
            return
        E = np.asarray(E, dtype=float) #handles scalar (e.g., monofrequency) and array input the same way
        x = E/self.verner_data['E_0'] - self.verner_data['y_0']
        y = np.sqrt(x**2+self.verner_data['y_1']**2)
        Fy = (((x-1)**2+self.verner_data['y_w']**2)
              *(y**((self.verner_data['P']-11.)/2.)
                /((1+np.sqrt(y/self.verner_data['y_a']))
                  **(self.verner_data['P']))))
        sigma_0 = self.verner_data['sigma_0']
        sigma = Fy*sigma_0
        E_max = self.verner_data['E_max']
        if self.Z <= 30:
            # Above the first inner-shell jump (Verner E_max), use the total over all shells
            # (K, L, M... from Verner & Yakovlev 1995, as in phfit2/CLOUDY). Below it this is
            # the same Verner et al. (1996) valence fit used above.
            sigma = np.where(E > E_max, phfit_cross_section(self.Z, self.Ne, E), sigma)
            E_max = np.inf #local only (Verner data not modified)
        
        if units == 'cm^2':
            sigma = sigma*1e-18
        elif units == 'Mb':
            pass
        if valid_range:
            return np.where(E <= E_max,
                            np.where(E >= self.verner_data['E_th'],
                                    sigma, 0),
                            0)
        else:
            return np.where(E >= self.verner_data['E_th'], sigma, 0)
        
        
    def cross_section_derivative(self, E, units='cm^2', valid_range=True,
                                 wrt='E'):
        sigma = self.cross_section(E, units=units, valid_range=valid_range)
        if np.all(sigma == 0.0):
            return sigma
        x = E/self.verner_data['E_0'] - self.verner_data['y_0']
        y = np.sqrt(x**2+self.verner_data['y_1']**2)
        dy_dx = x/y
        sqrt_y_ya = np.sqrt(y/self.verner_data['y_a'])
        t1 = 2*(x-1)/((x-1)**2+self.verner_data['y_w']**2)
        t2 = (self.verner_data['P']-11.)/(2*y)
        t2 -= self.verner_data['P']/(2*self.verner_data['y_a']*sqrt_y_ya*(1+sqrt_y_ya))
        t2 *= dy_dx
        dsigma_dx = sigma*(t1+t2)
        if wrt == 'E':
            return dsigma_dx/self.verner_data['E_0']
        elif wrt == 'lambda':
            return -dsigma_dx*(E*const.eV/const.hc)*(E/self.verner_data['E_0'])
        elif wrt == 'nu':
            return dsigma_dx*(const.h/self.verner_data['E_0'])
        elif wrt == 'x':
            return dsigma_dx
    
    
    def cross_section_second_derivative(self, E, units='cm^2', valid_range=True,
                                        wrt='E'):
        sigma = self.cross_section(E, self.Z, units=units, valid_range=valid_range)
        if np.all(sigma == 0.0):
            return sigma
        dsigma_dx = self.cross_section_derivative(E, units=units,
                                                  valid_range=valid_range,
                                                  wrt='x')
        x = E/self.verner_data['E_0'] - self.verner_data['y_0']
        y = np.sqrt(x**2+self.verner_data['y_1']**2)
        dy_dx = x/y
        d2y_dx2 = (y-x*dy_dx)/y**2
        sqrt_y_ya = np.sqrt(y/self.verner_data['y_a'])

        t1 = 2*(self.verner_data['y_w']**2-(x-1)**2)
        t1 /= ((x-1)**2+self.verner_data['y_w']**2)**2
        t2 = (self.verner_data['P']-11.)/(2*y)
        t2 -= self.verner_data['P']/(2*self.verner_data['y_a']*sqrt_y_ya*(1+sqrt_y_ya))
        t2 *= d2y_dx2
        t3 = self.verner_data['P']*(1+2*sqrt_y_ya)
        t3 /= (2*self.verner_data['y_a']*sqrt_y_ya*(1+sqrt_y_ya))**2*sqrt_y_ya
        t3 -= (self.verner_data['P']-11.)/(2*y**2) 
        t3 *= dy_dx**2
        # d2sigma_dx2 = dsigma_dx**2/sigma + sigma*(t1+t2+t3))
        d2sigma_dx2 = np.divide(dsigma_dx**2, sigma,
                                out=np.zeros_like(dsigma_dx), where=sigma!=0)
        d2sigma_dx2 += sigma*(t1+t2+t3)
        if wrt == 'E':
            return d2sigma_dx2/self.verner_data['E_0']**2
        elif wrt == 'lambda':
            coeff = (E*const.eV/const.hc)*(E/self.verner_data['E_0'])
            return d2sigma_dx2*coeff**2 + 2*dsigma_dx*coeff*(E*const.eV/const.hc)
        elif wrt == 'nu':
            return d2sigma_dx2*(const.h/self.verner_data['E_0'])**2
        elif wrt == 'x':
            return d2sigma_dx2
        
        
    def cross_section_third_derivative(self, E, units='cm^2', valid_range=True,
                                       wrt='E'):
        sigma = self.cross_section(E, units=units, valid_range=valid_range)
        if np.all(sigma == 0.0):
            return sigma
        dsigma_dx = self.cross_section_derivative(E, units=units,
                                                  valid_range=valid_range,
                                                  wrt='x')
        d2sigma_dx2 = self.cross_section_second_derivative(E, units=units,
                                                    valid_range=valid_range,
                                                    wrt='x')
        x = E/self.verner_data['E_0'] - self.verner_data['y_0']
        y = np.sqrt(x**2+self.verner_data['y_1']**2)
        dy_dx = x/y
        d2y_dx2 = (y-x*dy_dx)/y**2
        d3y_dx3 = (2*x*dy_dx-y*(x*d2y_dx2+2*dy_dx))/y**3
        sqrt_y_ya = np.sqrt(y/self.verner_data['y_a'])
        
        t1 = 4*(x-1)*((x-1)**2-3*self.verner_data['y_w']**2)
        t1 /= ((x-1)**2+self.verner_data['y_w']**2)**3
        t2 = (self.verner_data['P']-11.)/(2*y)
        t2 -= self.verner_data['P']/(2*self.verner_data['y_a']*sqrt_y_ya*(1+sqrt_y_ya))
        t2 *= d3y_dx3
        t3 = self.verner_data['P']*(1+2*sqrt_y_ya)
        t3 /= (2*self.verner_data['y_a']*sqrt_y_ya*(1+sqrt_y_ya))**2*sqrt_y_ya
        t3 -= (self.verner_data['P']-11.)/(2*y**2) 
        t3 *= 3*dy_dx*d2y_dx2
        t4 = -self.verner_data['P']*(3+8*sqrt_y_ya**2+9*sqrt_y_ya)
        t4 /= (2*self.verner_data['y_a']*sqrt_y_ya*(1+sqrt_y_ya))**3*sqrt_y_ya**2
        t4 += (self.verner_data['P']-11.)/(y**3)
        t4 *= (dy_dx)**3
        
        d3sigma_dx3 = 3*d2sigma_dx2 - 2*dsigma_dx**2/sigma
        d3sigma_dx3 *= dsigma_dx/sigma
        d3sigma_dx3 += sigma*(t1+t2+t3+t4)

        if wrt == 'E':
            return d3sigma_dx3/self.verner_data['E_0']**3
        elif wrt == 'lambda':
            c1 = (E*const.eV/const.hc)
            c2 = (E/self.verner_data['E_0'])
            return -c1**3*c2*(6*dsigma_dx + 6*c2*d2sigma_dx2 + c2**2*d3sigma_dx3)
        elif wrt == 'nu':
            return d3sigma_dx3*(const.h/self.verner_data['E_0'])**3
        elif wrt == 'x':
            return d3sigma_dx3

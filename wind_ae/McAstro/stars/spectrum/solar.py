import os
import pandas as pd

# Unsmoothed FISM2 daily high-resolution solar spectra (LISIRD fism_daily_hr) at 1 au,
# stored in the same format as the other spectra in wind_ae/spectra/ as 'fism2_solar_YYYY-MM-DD'.
# Replaces the old LISIRD web scraper (lisird.py).
_spectra_directory = (os.path.dirname(os.path.abspath(__file__))
                      +'/../../../spectra/')


def available_solar_dates(mission='fism2'):
    """Dates (YYYY-MM-DD) for which a stored solar spectrum exists."""
    prefix = mission+'_solar_'
    return sorted(f[len(prefix):] for f in os.listdir(_spectra_directory)
                  if f.startswith(prefix))


class solar_spectrum:
    def __init__(self, mission='fism2', date='2009-01-01', sort_values='wl'):
        """
        Description:
            Loads a stored solar spectrum (wl in cm, F_wl in erg/s/cm^2/cm at 1 au,
            unc, nu in 1/s, F_nu). Same interface as the old lisird_spectrum:
            .data, .wl_min, .wl_max, .mission, .date

        Keyword arguments:
            mission: Only 'fism2' is stored
            date: Date of observations (string format: YYYY-MM-DD)
            sort_values: Which value dataframe is sorted by
        """
        self.mission = mission
        self.date = date
        self.filename = f'{mission}_solar_{date}'
        filepath = _spectra_directory+self.filename
        if not os.path.isfile(filepath):
            raise FileNotFoundError(
                f"No stored {mission} solar spectrum for {date} (looked for spectra/{self.filename}). "
                f"Available dates: {available_solar_dates(mission)}.")
        self.data = pd.read_csv(filepath, comment='#', header=2)
        # Drop bad data points & sort by wavelength (files are already clean and sorted)
        self.data = self.data.loc[self.data['F_wl'] > 0]
        self.data = self.data.sort_values('wl').reset_index(drop=True)
        self.wl_min = self.data.iloc[0]['wl']
        self.wl_max = self.data.iloc[-1]['wl']
        if sort_values != 'wl':
            self.data = self.data.sort_values(sort_values)

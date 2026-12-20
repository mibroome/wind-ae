.. Wind-AE documentation master file, created by
   sphinx-quickstart on Tue Aug 19 03:18:05 2025.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Wind-AE Overview
===================================
.. raw:: html

   <a href="https://github.com/mibroome/wind-ae"
      class="wind-ae-button">
       Wind-AE Github
   </a>
   <br><br>

**Wind-AE** (pronounced /windy/) stands for "wind atmospheric escape" and is a relatively fast 1D, steady-state, 
hydrodynamic, non-isothermal, Parker wind relaxation code for modeling atmospheric escape based on 
`Murray-Clay et al. (2009) <https://ui.adsabs.harvard.edu/abs/2009ApJ...693...23M/abstract>`_ . 
**Wind-AE** is a forward model that solves the energy conservation, momentum conservation, and ionization equilibrium equations 
at the substellar point using the `Numerical Recipes in C <https://numerical.recipes/>`_ relaxation method. This allows **Wind-AE** to quickly compute 
the atmosphere mass loss rate as well as upper atmosphere (:math:`\gtrsim 100` microbar) velocity, temperature, density, 
and ionization structure as a function of altitude. 


**Wind-AE** updates `Murray-Clay et al. (2009) <https://ui.adsabs.harvard.edu/abs/2009ApJ...693...23M/abstract>`_ to allow for the modeling of atomic metals and multifrequency XUV 
stellar spectra (`Broome et al. (2025) <https://ui.adsabs.harvard.edu/abs/2025ApJ...995..198B/abstract>`_). 
As a relaxation code, **Wind-AE** runs quickly, but the relaxation method is sensitive to having a good initial guess for 
the solution in order to numerically converge to the final solution.

With that in mind, we provide a number of starting points for simulations in the ``saves/`` folder and include 
a python wrapper (:ref:`relax_wind`) which handles ramping from the initial guess to the goal solution.

If you use **Wind-AE**, please cite `Broome et al. (2025) <https://ui.adsabs.harvard.edu/abs/2025ApJ...995..198B/abstract>`_.

.. note::

   This project is under active development. Please report any bugs 
   via `Github <https://github.com/mibroome/wind-ae/issues>`_ or via email to broome.astro@gmail.com 
   and we appreciate your patience as we roll out changes.
 

Check out the :doc:`usage` section for further information, including
instructions on :ref:`installation` of the project.

AI Use Statement
===========================
We used Claude web (primarily model Sonnet 5.0) in **Wind-AE**'s v2.0 development to assist with refactoring **Wind-AE** for runtime improvements, with the implementation of the conductive cooling scheme in the code, and updating the docs for v2.0 release. All scientific content, methodology, and interpretations are the authors' own. The authors have reviewed and verified all code, outputs, and text, and take full responsibility for the integrity and accuracy of the work. Claude (model Opus 5.5) was also used to review a list of suspected bugs and to implement the fixes the authors approved.


Contents
--------
.. toctree::
   :maxdepth: 2
   :caption: Contents:

   self
   usage.rst
   installation.rst
   Quickstart
   relax_wind.rst
   windsoln.rst
   windsoln_variables.rst
   additional_modules.rst

Indices and Tables
==================
* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`

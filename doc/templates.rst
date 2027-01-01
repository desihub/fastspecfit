.. _templates:

=========
Templates
=========

``FastSpecFit`` models the stellar continuum using spectra from the Flexible
Stellar Population Synthesis code (`FSPS`_), with MIST isochrones and the C3K
stellar library. There are five templates, each with a constant star formation
rate in one bin of lookback time: 0-30 Myr, 30-100 Myr, 0.1-1.1 Gyr, 1.1-11.6
Gyr, and 11.6-13.7 Gyr. The files also have the iron emission templates which
are used to fit quasars with :ref:`fastqso<fastqso datamodel>`.

.. _template layouts:

File Layouts
------------

There are two file layouts, and ``FastSpecFit`` reads both of them.

* **Before version 4.0.0**, there is one set of templates at solar metallicity.
  The stars and nebular emission are added together, and there is a single dust
  emission spectrum. The last default version with this layout is ``2.3.0``.
* **Starting with version 4.0.0**, each component is separate, and the
  stars and nebular emission lines are on a grid of seven metallicities,
  :math:`\log_{10}(Z/Z_{\odot})` between -1 and +0.5. For now, ``FastSpecFit`` only
  uses the templates with solar metallicity.

At solar metallicity, the main difference between versions 2.3.0 and 4.0.0 is
that the nebular continuum, which only matters for the youngest template, is about
20% stronger. This hardly changes the results for BGS galaxies and LRGs, and the
changes are small for most ELGs. The differences are larger for quasars, whose
stellar properties are not reliable with either version.

Version ``4.1.0`` has new iron templates and no longer has the AGN torus, and version
``4.2.0``, which is the default, adds an iron template from DESI quasars (see :ref:`iron
templates`). Everything else is identical to version 4.0.0, so the results of ``fastspec``
and ``fastphot`` do not change. ``fastqso`` needs version 4.1.0 or later.

To use an older version, download it and use, for example, ``--templateversion
2.3.0``. ``fastqa`` and ``build_models`` use the same version of the templates as
the catalog, so keep the older files if you have older catalogs.

In the newer layout:

* The nebular continuum is from `PyNeb`_, on a grid of electron temperatures. The
  temperature at each metallicity is from a fit to the galaxies in `Scholte et
  al. (2026)`_. There are almost no measurements above
  :math:`\log_{10}(Z/Z_{\odot})=-0.2`, so it is an extrapolation there.
* The emission lines are from the FSPS (Cloudy) grid, at the metallicity of the
  stars. This grid covers -1.3 to +0.3 dex and there is no extrapolation, so
  templates with a lower (higher) metallicity use the lines at -1.3 (+0.3) dex.
* The dust emission is from Draine & Li (2007), with separate spectra for the
  diffuse dust and photodissociation regions, on a grid of PAH fractions.
* There are several iron templates; see :ref:`iron templates`.

The docstring of ``bin/build-templates`` describes every extension.

.. _iron templates:

Iron Templates
--------------

``fastqso`` uses the ``DESI`` template. It was measured from the spectra of 3,672 luminous
quasars at z = 0.6-0.95 in the Loa production, where nearly every spectrum covers all of
2260-5080 Angstroms in the rest frame, i.e., both the UV and optical iron, the Balmer
continuum, and H-beta. At other wavelengths, it is joined to templates from the literature,
which are all from one narrow-line quasar, I Zw 1, and were broadened to the same width:

====================== ==========================================================
Rest wavelength (A)    Source
====================== ==========================================================
1250-2200              Vestergaard & Wilkes (2001)
2200-2350              Tsuzuki et al. (2006)
2350-2450              Linear transition
**2450-5000**          **DESI**
5000-5070              Linear transition
5070-7485              Boroson & Green (1992), scaled to the flux of the DESI
                       template at 4434-4684 Angstroms
====================== ==========================================================

In a fit of 3,737 quasars which were not used to make it, the median residuals at 2260-5080
Angstroms decrease from about 4% of the continuum, with the templates from the literature, to
0.5%. (This is without the smooth continuum.) Note that:

* The lines have the average width of these quasars, 2000 km/s (sigma), so the template
  cannot be used for narrower lines.
* It is an average, and quasars have different ratios of UV to optical iron (by a factor of
  about four), so ``fastqso`` fits them separately, divided at 4000 Angstroms. The ratio in the
  template is the median one.
* The smooth part of the iron emission is nearly degenerate with the power law, so it still
  depends on the templates from the literature, which were the starting point. It is uncertain
  by about 10% of the mean UV iron, and so are the absolute iron fluxes. The structure on smaller
  scales is uncertain by about 2%.
* It is not an improvement outside of 2450-5000 Angstroms, i.e., for most of the spectrum of
  quasars at z > 2.

Possible improvements are a template from narrow-line quasars, and DESI spectra at other
redshifts to extend it to about 1250 and 7000 Angstroms.

The files also have the ``COMBINED`` template, which only uses the ones from the literature
and was the default in version 4.1.0; each of its parts; and the templates of Salviander et
al. (2007) and Park et al. (2022). The ``FEINFO`` extension has the wavelength range, source, and
line width of each one. The ``FETEMPL`` header keyword of a catalog is the name of the template
which was used.

.. _building templates:

Building Templates
------------------

You only need to build templates to change them. ``bin/build-templates`` needs
`python-fsps`_, which must be compiled with the C3K_R3K stellar library, and
PyNeb. From a clone of ``fastspecfit``::

  git clone --recursive https://github.com/moustakas/python-fsps.git $HOME/code/python-fsps
  export SPS_HOME=$HOME/code/python-fsps/src/fsps/libfsps

  conda env create -f etc/build-templates-env.yml
  conda activate ftemplates
  python -m pip install --no-cache-dir $HOME/code/python-fsps
  python -m pip install .

Then copy the 11 ``.spectra.bin`` files (628 MB) of the stellar library to
``$SPS_HOME/SPECTRA/C3K_R3K``. They are too large for git, so ask the developers
for them. ``$SPS_HOME`` must also be set when building templates. To check that
everything works, this command should print ``(b'mist', b'c3k_r3k_afe+0.0',
b'DL07')``::

  python -c "import fsps; print(fsps.StellarPopulation().libraries)"

To build the default templates, which takes a few minutes::

  build-templates --version 4.2.0 --templatedir /path/to/templates \
    --origdir /path/to/templates/original --mp 4

where ``--origdir`` has the input files listed in the docstring of the script.
The ages, metallicities, and electron temperatures can be any length. For
example, for young, metal-poor galaxies with hot gas::

  build-templates --version 1.0.0 --tag custom --templatedir /path/to/templates \
    --origdir /path/to/templates/original --agelims 0,0.004,0.01,0.03,0.1,1.0 \
    --logmets=-1.6 --te-grid 20000,25000,30000 --te 26000

Use the ``--templates`` option of ``fastspec`` to fit with them. Add ``--no-agn`` if you do
not need the iron templates.

To replace only the iron templates of an existing file, which does not need
``python-fsps``, use ``--update-agn``::

  build-templates --version 4.2.0 --templatedir /path/to/templates \
    --origdir /path/to/templates/original \
    --update-agn $FTEMPLATES_DIR/4.1.0/ftemplates-chabrier-4.1.0.fits

The DESI iron template is one of the input files, ``fetemplate-desi-1.0.fits``. It is made with
``build-iron-templates``, which chooses the quasars, makes rest-frame spectra from a
``fastqso`` catalog of them, and measures the template; see its docstring for all the steps.

The unit tests on GitHub download the default templates, so a new version has to
be installed in the public directory before it can become the default.

.. _`FSPS`: https://github.com/cconroy20/fsps
.. _`PyNeb`: https://github.com/Morisset/PyNeb_devel
.. _`python-fsps`: https://github.com/moustakas/python-fsps
.. _`Scholte et al. (2026)`: https://arxiv.org/abs/2601.02463

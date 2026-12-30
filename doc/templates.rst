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

Version ``4.1.0``, which is the default, has new iron templates and no longer has the
AGN torus. Everything else is identical to version 4.0.0, so the results of
``fastspec`` and ``fastphot`` do not change. ``fastqso`` needs version 4.1.0 or later.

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
* There are several iron templates, from the literature. ``fastqso`` uses the
  ``COMBINED`` one, which joins the templates of Vestergaard & Wilkes (2001), Tsuzuki
  et al. (2006), and Boroson & Green (1992).

The docstring of ``bin/build-templates`` describes every extension.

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

  build-templates --version 4.1.0 --templatedir /path/to/templates \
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

  build-templates --version 4.1.0 --templatedir /path/to/templates \
    --origdir /path/to/templates/original \
    --update-agn $FTEMPLATES_DIR/4.0.0/ftemplates-chabrier-4.0.0.fits

The unit tests on GitHub download the default templates, so a new version has to
be installed in the public directory before it can become the default.

.. _`FSPS`: https://github.com/cconroy20/fsps
.. _`PyNeb`: https://github.com/Morisset/PyNeb_devel
.. _`python-fsps`: https://github.com/moustakas/python-fsps
.. _`Scholte et al. (2026)`: https://arxiv.org/abs/2601.02463

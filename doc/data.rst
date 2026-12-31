.. _data:

Working with FastSpecFit Data
==============================

.. contents:: Contents
    :depth: 2

This page is for users working with existing ``FastSpecFit`` catalogs — either
from a public DESI data release or produced locally. See the :ref:`VACs<vacs>`
page for links to the public catalogs, and the :ref:`fastspec<fastspec
datamodel>` and :ref:`fastphot<fastphot datamodel>` data model pages for
complete column descriptions and units. For worked examples, see the
:ref:`Tutorials<tutorials>` page.

Reading a Catalog
-----------------

The recommended way to open a ``FastSpecFit`` output file is
:func:`fastspecfit.io.read_fastspecfit`, which returns the catalog tables as
:class:`astropy.table.Table` objects::

   from fastspecfit.io import read_fastspecfit

   fastfile = '/path/to/fastspec-iron-main-dark.fits'
   cat = read_fastspecfit(fastfile)

The attributes of the returned object are:

- ``cat.meta`` — targeting metadata and photometry (the ``METADATA`` extension).
- ``cat.specphot`` — stellar continuum and spectrophotometric measurements such
  as stellar masses and absolute magnitudes (the ``SPECPHOT`` extension).
- ``cat.fastfit`` — emission-line fitting results, or ``None`` in ``fastphot``
  mode (the ``FASTSPEC`` extension).
- ``cat.coadd_type`` — coadd type string from the file header (e.g., ``healpix``).
- ``cat.mode`` — fitting mode; e.g., ``cat.mode.name`` is ``fastspec``.
- ``cat.models`` — model spectra (the optional ``MODELS`` extension), or ``None``
  if they were not requested; see :ref:`below<model spectra>`.
- ``cat.absorption`` — masked absorption in the spectra of quasars (the ``ABSORPTION``
  extension of ``fastqso`` catalogs), or ``None``. Only read with
  ``read_absorption=True``; see :ref:`fastqso absorption`.

The tables (except ``cat.absorption``) are row-matched. Use the ``metadata_columns``, ``specphot_columns``,
and ``fastspec_columns`` arguments to only read some of the columns, and
``rows``, ``survey``, or ``program`` to only read some of the objects.

.. note::

   Before version 4.0.0, ``read_fastspecfit`` returned a tuple. To update
   existing code, replace::

      meta, specphot, fastfit, coadd_type, fastphot = read_fastspecfit(fastfile)

   with::

      cat = read_fastspecfit(fastfile)
      meta, specphot, fastfit = cat.meta, cat.specphot, cat.fastfit

.. _`reading merged catalogs`:

Merged HDF5 Catalogs
--------------------

Starting with version 4.0.0, the :ref:`merged catalogs<merged catalogs>` are in
HDF5 format. Each catalog is divided into three row-matched files, so that you
only have to download and read what you need:

========================== =====================================================================
File                       Contents
========================== =====================================================================
``fastspec-*.h5``          ``METADATA`` and ``SPECPHOT`` tables (e.g., redshifts, photometry,
                           stellar masses, and velocity dispersions).
``fastspec-*-lines.h5``    ``AMP``, ``FLUX``, ``EW``, ``SIGMA``, and ``VSHIFT`` of every emission
                           line, and their inverse variances, from the ``FASTSPEC`` table.
``fastspec-*-extra.h5``    All the other columns of the ``FASTSPEC`` table (e.g., ``BOXFLUX``,
                           ``CONT``, doublet ratios, and the smooth continuum).
========================== =====================================================================

The ``fastphot`` catalogs only have the first file, which in ``fastqso`` catalogs also
has the ``ABSORPTION`` table. The columns are the same as
in the :ref:`fastspec<fastspec datamodel>` and :ref:`fastphot<fastphot
datamodel>` data models.

These catalogs can have tens of millions of objects, so always specify the
columns. Use the name of the first file; ``read_fastspecfit`` opens the others,
which must be in the same directory, only if they have a column you request::

   from fastspecfit.io import read_fastspecfit

   cat = read_fastspecfit('fastspec-loa-sv.h5', survey='sv3', program=['bright', 'dark'],
                          metadata_columns=['TARGETID', 'SURVEY', 'PROGRAM', 'Z'],
                          specphot_columns=['LOGMSTAR'],
                          fastspec_columns=['HALPHA_FLUX', 'HALPHA_FLUX_IVAR'])

With ``fastspec_columns=[]``, the ``FASTSPEC`` table is not read. To get all the
measurements of a few objects, first find their rows::

   import numpy as np

   ids = read_fastspecfit(h5file, metadata_columns=['TARGETID'],
                          specphot_columns=['TARGETID'], fastspec_columns=[])
   rows = np.flatnonzero(np.isin(ids.meta['TARGETID'], targetids))
   cat = read_fastspecfit(h5file, rows=rows)

.. important::

   A target can be observed in more than one survey and program, so ``TARGETID``
   is not necessarily unique in the ``sv`` and ``special`` catalogs. Use
   ``SURVEY``, ``PROGRAM``, and ``TARGETID`` to match them to other catalogs.

The files can also be read without ``FastSpecFit``, using any HDF5 library. Each
table is a group and each column is a dataset, with its units (if any) in the
``unit`` attribute, and the FITS header keywords are attributes of the file. The
strings are stored as bytes::

   import h5py

   with h5py.File('fastspec-loa-main-dark.h5') as h5file:
       redshift = h5file['METADATA/Z'][:]
       survey = h5file['METADATA/SURVEY'].asstr()[:]
       vdisp_unit = h5file['SPECPHOT/VDISP'].attrs['unit']
       specprod = h5file.attrs['SPECPROD']

In this case, make sure the files are from the same version of the catalog: the
``ROWHASH`` attribute of row-matched files is the same.

.. _`output precision`:

Precision of the Measurements
-----------------------------

Starting with version 4.0.0, the measurements are rounded to a precision which
is much smaller than their typical uncertainties, because meaningless digits
make the compressed files much larger:

=============================================== ============= =======================
Columns                                         Mantissa bits Largest rounding error
=============================================== ============= =======================
Absolute magnitudes, K-corrections, and         16            0.0008%, or about 0.0001
logarithmic quantities (e.g., ``LOGMSTAR``)                   mag or dex
First line moments, if measured                 20            0.004 Angstroms
Chi-squared                                     24            :math:`3\times10^{-8}` (relative)
Inverse variances                               8             0.2%
All other measurements (e.g., emission lines)   13            0.006%
=============================================== ============= =======================

The columns of the ``METADATA`` table (e.g., redshifts, coordinates, and
photometry) and the coefficients which define the best-fitting model
(``COEFF``, ``SMOOTHKNOTS_{B,R,Z}``, and ``SMOOTHCOEFF_{B,R,Z}``) are not
rounded. The per-healpix and merged catalogs have identical values.

.. _`model spectra`:

Model Spectra
-------------

Use :func:`fastspecfit.models.build_models` to build the best-fitting model
spectra of an object from any catalog, including the merged ones. It requires
the stellar templates (see :ref:`install`)::

   from fastspecfit.io import read_fastspecfit
   from fastspecfit.models import build_models

   cat = read_fastspecfit(fastfile, rows=[0])
   models = build_models(cat, row=0)

The attributes of the returned object are:

- ``models.wave`` — observed-frame wavelengths in Angstroms.
- ``models.continuum`` — stellar continuum.
- ``models.smooth`` — smooth continuum correction.
- ``models.lines`` — emission lines.
- ``models.total`` — sum of the three.

The spectra are corrected for Galactic extinction and scaled to the DESI
spectrum, in units of :math:`10^{-17}~{\rm erg}~{\rm s}^{-1}~{\rm cm}^{-2}~\AA^{-1}`.
By default they are *not* convolved with the DESI resolution, and can be evaluated
at any wavelength; the smooth continuum is only defined within the DESI spectrum::

   import numpy as np
   models = build_models(cat, wave=np.arange(3000., 20000., 1.))

To compare the models with the data, provide the DESI spectra, whose resolution
matrix is then applied to the models::

   from desispec.io import read_spectra
   models = build_models(cat, coadd=read_spectra(coaddfile))

The smooth continuum of an individual camera can also be evaluated without the
templates::

   from fastspecfit.continuum import eval_smooth_continuum
   smooth = eval_smooth_continuum(wave, cat.fastfit['SMOOTHKNOTS_B'][0],
                                  cat.fastfit['SMOOTHCOEFF_B'][0])

.. note::

   Catalogs generated before version 4.0.0 (e.g., Iron and Loa) do not have
   everything needed to build the models. Instead, the models are in the
   ``MODELS`` extension of the per-healpix files (but not the merged
   catalogs), and ``build_models`` returns them if the catalog is read using::

      cat = read_fastspecfit(fastfile, read_models=True)

   Starting with version 4.0.0, the ``MODELS`` extension is only written if
   ``fastspec`` is called with ``--write-models``. The ``cat.models`` array has
   shape ``(N, 3, Nwave)``, where the three components are the stellar
   continuum, the smooth continuum correction, and the emission lines, and the
   wavelengths are in ``cat.models_wave``.

Accessing Key Quantities
------------------------

The tables are standard :class:`astropy.table.Table` objects that support column access, boolean masking, and cross-matching. A few
commonly used quantities:

.. code-block:: python

   import numpy as np
   from fastspecfit.io import read_fastspecfit

   cat = read_fastspecfit(fastfile)

   # Redshifts and stellar masses
   redshift = cat.meta['Z']
   logmstar = cat.specphot['LOGMSTAR']

   # H-alpha flux and signal-to-noise
   halpha_flux = cat.fastfit['HALPHA_FLUX']
   halpha_snr  = halpha_flux * np.sqrt(cat.fastfit['HALPHA_FLUX_IVAR'])

   # Select star-forming galaxies with significant H-alpha detections
   sf = (halpha_snr > 3) & (logmstar > 9)
   print(f'{sf.sum()} star-forming galaxies selected')

See the :ref:`fastspec data model<fastspec datamodel>` for a complete
description of every column.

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

The tables are row-matched.

.. note::

   Before version 4.0.0, ``read_fastspecfit`` returned a tuple. To update
   existing code, replace::

      meta, specphot, fastfit, coadd_type, fastphot = read_fastspecfit(fastfile)

   with::

      cat = read_fastspecfit(fastfile)
      meta, specphot, fastfit = cat.meta, cat.specphot, cat.fastfit

.. _`model spectra`:

Model Spectra
-------------

Use :func:`fastspecfit.models.build_models` to build the best-fitting model
spectra of an object from any catalog, including the merged ones. It requires
the stellar templates (see :ref:`install`)::

   from fastspecfit.io import read_fastspecfit
   from fastspecfit.models import build_models

   cat = read_fastspecfit(fastfile)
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

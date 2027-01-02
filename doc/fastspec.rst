.. _fastspec datamodel:

===================
Fastspec Data Model
===================

:Summary: Spectrophotometric fitting results.
:Naming Convention:
    ``fastspec-SURVEY-PROGRAM-HEALPIX.fits.gz``, where
    ``SURVEY`` is the survey name (e.g., *main* or *sv3*), ``PROGRAM`` is the
    program name (e.g., *bright* or *dark*), and ``HEALPIX`` is the healpixel number.
:Regex: ``fastspec-(cmx|main|special|sv1|sv2|sv3)-(backup|bright|dark|other)-[0-9]+\.fits.gz``
:File Type: FITS

.. important::

   This page documents the data model of the *current* (development) version of
   ``FastSpecFit``. The data model has evolved substantially between releases,
   so if you are working with a public value-added catalog (VAC), the columns
   described here may not match your files. Each VAC page (e.g., :ref:`Fuji
   <fuji vac>`, :ref:`Iron <iron vac>`, :ref:`Loa <loa vac>`) links to the
   documentation build that matches the ``FastSpecFit`` version used to
   produce it, in its "Data Content & Access" table.

.. note::

   This page describes the per-healpix FITS files. The merged catalogs have the
   same columns but are in HDF5 format; see :ref:`Merged HDF5 Catalogs<reading
   merged catalogs>`. The measurements are rounded as described in
   :ref:`Precision of the Measurements<output precision>`.

Contents
========

====== ============ ======== ======================
Number EXTNAME      Type     Contents
====== ============ ======== ======================
HDU00_ PRIMARY      IMAGE    Keywords only.
HDU01_ METADATA     BINTABLE Table with sample metadata.
HDU02_ SPECPHOT     BINTABLE Table with spectrophotometric quantities.
HDU03_ FASTSPEC     BINTABLE Table with spectral fitting results.
HDU04_ MODELS       IMAGE    Model continuum, smooth continuum, and emission-line spectra (optional).
====== ============ ======== ======================

FITS Header Units
=================

HDU00
-----

EXTNAME = PRIMARY

Required Header Keywords
~~~~~~~~~~~~~~~~~~~~~~~~

.. dropdown:: Required Header Keywords Table
    :open:

    .. rst-class:: keywords

    ======== ================ ===== ==============================================================================
    KEY      Example Value    Type  Comment
    ======== ================ ===== ==============================================================================
    SPECPROD iron             str   Spectroscopic production name.
    COADDTYP healpix          str   Type of spectral coadd (healpix|cumulative|pernight|perexp).
    FITMODE  fastspec         str   Fitting mode (fastspec|fastphot|fastqso|stackfit); not present before version 4.0.0.
    INPUTZ   F                bool  Input redshifts provided.
    INPUTS   F                bool  Input seeds provided.
    CONSAGE  F                bool  Stellar population synthesis ages constrained by redshift.
    USEQNET  T                bool  QuasarNet redshifts used where applicable.
    NMONTE   50               int   Number of Monte Carlo realizations.
    SEED     1                int   Random seed used for Monte Carlo realizations.
    VDISPNOM 150.0            float Nominal velocity dispersion (km/s).
    VDISPBND 50.0,500.0       str   Velocity dispersion bounds (km/s).
    TAUVBND  0.0,2.0          str   Bounds on the *V*-band optical depth.
    SLOPEBND -0.7,-0.7        str   Bounds on the slope of the dust attenuation curve.
    COSMO    DESI             str   Cosmology (DESI|flatLCDM); not present before version 4.0.0.
    OMEGAM   0.3              float Matter density parameter; only present if COSMO is not DESI.
    NOSCORR  F                bool  No smooth continuum correction derived.
    SMKNOTS  800.0            float Approximate knot spacing of the smooth continuum (Angstrom).
    NOPHOTO  F                bool  No fitting to photometry carried out.
    BRDLFIT  T                bool  Broad Balmer emission-line modeling attempted.
    OPTLINES T                bool  Optional emission lines fitted; not present before version 4.2.0.
    UFLOOR   0.01             float Spectroscopic fractional uncertainty floor.
    FLUXCAL  0.05             float Fractional flux-calibration uncertainty; not present before version 4.1.0.
    CHECKSUM ZHWHZHVFZHVFZHVF str   HDU checksum updated 2022-08-02T19:06:22
    DATASUM  0                str   data unit checksum updated 2022-08-02T19:06:22
    ======== ================ ===== ==============================================================================

Empty HDU.

HDU01
-----

EXTNAME = METADATA

Metadata associated with each object fitted.

Required Header Keywords
~~~~~~~~~~~~~~~~~~~~~~~~

.. dropdown:: Required Header Keywords Table
    :open:

    .. rst-class:: keywords

    ======== ================ ==== ==============================================
    KEY      Example Value    Type Comment
    ======== ================ ==== ==============================================
    NAXIS1   339              int  length of dimension 1
    NAXIS2   338              int  length of dimension 2
    CHECKSUM hFY6jCV3hCV3hCV3 str  HDU checksum updated 2022-08-03T14:25:08
    DATASUM  1759692941       str  data unit checksum updated 2022-08-03T14:25:08
    ======== ================ ==== ==============================================

Required Data Table Columns
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. rst-class:: columns

====================== =========== ========== ==========================================
Name                   Type        Units      Description
====================== =========== ========== ==========================================
              TARGETID   int64                Unique target ID.
           SURVEY [1]_  bytes3                Survey name.
          PROGRAM [1]_  bytes6                Program name.
          HEALPIX [1]_   int32                Healpixel number.
           TILEID [2]_   int32                Tile ID number.
            FIBER [2]_   int32                Fiber number.
            NIGHT [2]_   int32                Night of observation.
            EXPID [3]_   int32                Exposure ID number.
           TILEID_LIST    str?                List of tile IDs that went into healpix coadd.
                    RA float64            deg Right ascension from target catalog.
                   DEC float64            deg Declination from target catalog.
     COADD_FIBERSTATUS   int64                Fiber status bit.
       CMX_TARGET [5]_   int64                Commissioning (CMX) targeting bit.
           DESI_TARGET   int64                DESI targeting bit.
            BGS_TARGET   int64                BGS targeting bit.
            MWS_TARGET   int64                MWS targeting bit.
           SCND_TARGET   int64                Secondary target targeting bit.
  SV1_DESI_TARGET [5]_   int64                SV1 DESI targeting bit.
   SV1_BGS_TARGET [5]_   int64                SV1 BGS targeting bit.
   SV1_MWS_TARGET [5]_   int64                SV1 MWS targeting bit.
  SV2_DESI_TARGET [5]_   int64                SV2 DESI targeting bit.
   SV2_BGS_TARGET [5]_   int64                SV2 BGS targeting bit.
   SV2_MWS_TARGET [5]_   int64                SV2 MWS targeting bit.
  SV3_DESI_TARGET [5]_   int64                SV3 DESI targeting bit.
   SV3_BGS_TARGET [5]_   int64                SV3 BGS targeting bit.
   SV3_MWS_TARGET [5]_   int64                SV3 MWS targeting bit.
  SV1_SCND_TARGET [5]_   int64                SV1 secondary targeting bit.
  SV2_SCND_TARGET [5]_   int64                SV2 secondary targeting bit.
  SV3_SCND_TARGET [5]_   int64                SV3 secondary targeting bit.
                     Z float64                Redshift from Redrock or, for some QSO targets, QuasarNet.
                 ZWARN    int8                Redshift warning bitmask from Redrock or, for some QSO targets, QuasarNet.
             DELTACHI2 float64                Redrock delta-chi-squared.
              SPECTYPE    str6                Redrock spectral classification type.
               SUBTYPE   str20                Redrock spectral subtype.
                  Z_RR float64                Redrock redshift.
              ZWARN_RR    int8                Redrock zwarning bit.
             TSNR2_BGS float32                Template signal-to-noise ratio squared for BGS targets.
             TSNR2_LRG float32                Like TSNR2_BGS but for LRG targets.
             TSNR2_ELG float32                Like TSNR2_BGS but for ELG targets.
             TSNR2_QSO float32                Like TSNR2_BGS but for QSO targets.
             TSNR2_LYA float32                Like TSNR2_BGS but for LYA targets.
               PHOTSYS    str1                Photometric system (*N* or *S*).
                 LS_ID   int64                Unique Legacy Surveys ID (for DR11, LS_ID_DR11, which is encoded differently).
           FIBERFLUX_G float32           nmgy Fiber *g*-band flux corrected for Galactic extinction.
           FIBERFLUX_R float32           nmgy Like FIBERFLUX_G but for the *r*-band.
           FIBERFLUX_Z float32           nmgy Like FIBERFLUX_G but for the *z*-band.
        FIBERTOTFLUX_G float32           nmgy Fibertot *g*-band flux corrected for Galactic extinction.
        FIBERTOTFLUX_R float32           nmgy Like FIBERTOTFLUX_G but for the *r*-band.
        FIBERTOTFLUX_Z float32           nmgy Like FIBERTOTFLUX_G but for the *z*-band.
                FLUX_G float32           nmgy Total *g*-band flux corrected for Galactic extinction.
                FLUX_R float32           nmgy Like FLUX_G but for the *r*-band.
                FLUX_Z float32           nmgy Like FLUX_G but for the *z*-band.
               FLUX_W1 float32           nmgy Like FLUX_G but for the *W1*-band.
               FLUX_W2 float32           nmgy Like FLUX_G but for the *W2*-band.
               FLUX_W3 float32           nmgy Like FLUX_G but for the *W3*-band.
               FLUX_W4 float32           nmgy Like FLUX_G but for the *W4*-band.
           FLUX_IVAR_G float32      1 / nmgy2 Inverse variance of FLUX_G corrected for Galactic extinction.
           FLUX_IVAR_R float32      1 / nmgy2 Like FLUX_IVAR_G but for the *r*-band.
           FLUX_IVAR_Z float32      1 / nmgy2 Like FLUX_IVAR_G but for the *z*-band.
          FLUX_IVAR_W1 float32      1 / nmgy2 Like FLUX_IVAR_G but for the *W1*-band.
          FLUX_IVAR_W2 float32      1 / nmgy2 Like FLUX_IVAR_G but for the *W2*-band.
          FLUX_IVAR_W3 float32      1 / nmgy2 Like FLUX_IVAR_G but for the *W3*-band.
          FLUX_IVAR_W4 float32      1 / nmgy2 Like FLUX_IVAR_G but for the *W4*-band.
      FRACFLUX_G [11]_ float32                Flux from neighboring sources relative to the flux of the object in the *g*-band.
            FRACFLUX_R float32                Like FRACFLUX_G but for the *r*-band.
            FRACFLUX_Z float32                Like FRACFLUX_G but for the *z*-band.
           FRACFLUX_W1 float32                Like FRACFLUX_G but for the *W1*-band.
           FRACFLUX_W2 float32                Like FRACFLUX_G but for the *W2*-band.
           FRACFLUX_W3 float32                Like FRACFLUX_G but for the *W3*-band.
           FRACFLUX_W4 float32                Like FRACFLUX_G but for the *W4*-band.
                   EBV float32            mag Milky Way foreground color excess.
     MW_TRANSMISSION_G float32                Milky Way foreground dust transmission factor [0-1] in the *g*-band.
     MW_TRANSMISSION_R float32                Like MW_TRANSMISSION_G but for the *r*-band.
     MW_TRANSMISSION_Z float32                Like MW_TRANSMISSION_G but for the *z*-band.
    MW_TRANSMISSION_W1 float32                Like MW_TRANSMISSION_G but for the *W1*-band.
    MW_TRANSMISSION_W2 float32                Like MW_TRANSMISSION_G but for the *W2*-band.
    MW_TRANSMISSION_W3 float32                Like MW_TRANSMISSION_G but for the *W3*-band.
    MW_TRANSMISSION_W4 float32                Like MW_TRANSMISSION_G but for the *W4*-band.
====================== =========== ========== ==========================================

HDU02
-----

EXTNAME = SPECPHOT

Spectrophotometric measurements. See :ref:`Uncertainties<uncertainty notes>` for
how the inverse variances are estimated.

Required Header Keywords
~~~~~~~~~~~~~~~~~~~~~~~~

.. dropdown:: Required Header Keywords Table
    :open:

    .. rst-class:: keywords

    ======== ================ ==== ==============================================
    KEY      Example Value    Type Comment
    ======== ================ ==== ==============================================
    NAXIS1   3115             int  length of dimension 1
    NAXIS2   338              int  length of dimension 2
    CHECKSUM WLDnaKDlWKDlaKDl str  HDU checksum updated 2022-08-03T14:25:08
    DATASUM  756558178        str  data unit checksum updated 2022-08-03T14:25:08
    ======== ================ ==== ==============================================

Required Data Table Columns
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. rst-class:: columns

============================= ============ ============================= ============================================
Name                          Type         Units                         Description
============================= ============ ============================= ============================================
                     TARGETID        int64                               Unique target ID.
                  SURVEY [1]_       bytes3                               Survey name.
                 PROGRAM [1]_       bytes6                               Program name.
                 HEALPIX [1]_        int32                               Healpixel number.
                  TILEID [2]_        int32                               Tile ID number.
                   NIGHT [2]_        int32                               Night of observation.
                   FIBER [2]_        int32                               Fiber number.
                   EXPID [3]_        int32                               Exposure ID number.
                         SEED        int64                               Random seed used for Monte Carlo realizations.
                    CHI2 [8]_      float64                               Chi-squared of the full model (continuum plus emission lines).
                    CHI2_LINE      float64                               Chi-squared of the emission-line model.
                   NDATA_LINE        int32                               Number of pixels used to compute CHI2 and CHI2_LINE.
                   NFREE_LINE        int32                               Number of free parameters of the emission-line model.
               CHI2_CONT [8]_      float64                               Chi-squared of the stellar continuum fit to the spectroscopy and photometry.
                   NDATA_CONT        int32                               Number of pixels and bandpasses used to compute CHI2_CONT.
               CHI2_PHOT [8]_      float64                               Chi-squared of the stellar continuum fit to the broadband photometry.
                   NDATA_PHOT        int32                               Number of bandpasses used to compute CHI2_PHOT.
           PHOT_FITBITS [11]_        int32                               Bitmask of the bandpasses which were fit.
                   NFREE_CONT        int32                               Number of free parameters of the stellar continuum fit.
                 FLUX_SYNTH_G      float32                          nmgy *g*-band flux (in the PHOTSYS system) synthesized from the observed spectrum, using the best-fitting model in masked pixels and corrected for Galactic extinction.
                 FLUX_SYNTH_R      float32                          nmgy Like FLUX_SYNTH_G but for the *r*-band.
                 FLUX_SYNTH_Z      float32                          nmgy Like FLUX_SYNTH_G but for the *z*-band.
       FLUX_SYNTH_SPECMODEL_G      float32                          nmgy *g*-band flux (in the PHOTSYS system) synthesized from the best-fitting spectroscopic model.
       FLUX_SYNTH_SPECMODEL_R      float32                          nmgy Like FLUX_SYNTH_SPECMODEL_G but in the *r*-band.
       FLUX_SYNTH_SPECMODEL_Z      float32                          nmgy Like FLUX_SYNTH_SPECMODEL_G but in the *z*-band.
       FLUX_SYNTH_PHOTMODEL_G      float32                          nmgy *g*-band flux (in the PHOTSYS system) synthesized from the best-fitting photometric model.
       FLUX_SYNTH_PHOTMODEL_R      float32                          nmgy Like FLUX_SYNTH_PHOTMODEL_G but in the *r*-band.
       FLUX_SYNTH_PHOTMODEL_Z      float32                          nmgy Like FLUX_SYNTH_PHOTMODEL_G but in the *z*-band.
      FLUX_SYNTH_PHOTMODEL_W1      float32                          nmgy Like FLUX_SYNTH_PHOTMODEL_G but in the *W1*-band.
      FLUX_SYNTH_PHOTMODEL_W2      float32                          nmgy Like FLUX_SYNTH_PHOTMODEL_G but in the *W2*-band.
      FLUX_SYNTH_PHOTMODEL_W3      float32                          nmgy Like FLUX_SYNTH_PHOTMODEL_G but in the *W3*-band.
      FLUX_SYNTH_PHOTMODEL_W4      float32                          nmgy Like FLUX_SYNTH_PHOTMODEL_G but in the *W4*-band.
              ABSMAG00_U [4]_      float32                           mag Absolute magnitude in Johnson/Cousins *U*-band band-shifted to z=0.0 (h=1.0).
              ABSMAG00_IVAR_U      float32                      1 / mag2 Inverse variance of ABSMAG00_U.
             ABSMAG00_SYNTH_U      float32                           mag Synthesized absolute magnitude in Johnson/Cousins *U*-band band-shifted to z=0.0 (h=1.0).
        ABSMAG00_SYNTH_IVAR_U      float32                      1 / mag2 Inverse variance of ABSMAG00_SYNTH_U.
              ABSMAG00_B [4]_      float32                           mag Like ABSMAG00_U but for Johnson/Cousins *B*-band.
              ABSMAG00_IVAR_B      float32                      1 / mag2 Like ABSMAG00_IVAR_U but for Johnson/Cousins *B*-band.
             ABSMAG00_SYNTH_B      float32                           mag Like ABSMAG00_SYNTH_U but for Johnson/Cousins *B*-band.
        ABSMAG00_SYNTH_IVAR_B      float32                      1 / mag2 Like ABSMAG00_SYNTH_IVAR_U but for Johnson/Cousins *B*-band.
              ABSMAG00_V [4]_      float32                           mag Like ABSMAG00_U but for Johnson/Cousins *V*-band.
              ABSMAG00_IVAR_V      float32                      1 / mag2 Like ABSMAG00_IVAR_U but for Johnson/Cousins *V*-band.
             ABSMAG00_SYNTH_V      float32                           mag Like ABSMAG00_SYNTH_U but for Johnson/Cousins *V*-band.
        ABSMAG00_SYNTH_IVAR_V      float32                      1 / mag2 Like ABSMAG00_SYNTH_IVAR_U but for Johnson/Cousins *V*-band.
      ABSMAG00_TWOMASS_J [4]_      float32                           mag Absolute magnitude in 2MASS *J*-band band-shifted to z=0.0 (h=1.0).
      ABSMAG00_IVAR_TWOMASS_J      float32                      1 / mag2 Inverse variance of ABSMAG00_TWOMASS_J.
     ABSMAG00_SYNTH_TWOMASS_J      float32                           mag Synthesized absolute magnitude in 2MASS *J*-band band-shifted to z=0.0 (h=1.0).
ABSMAG00_SYNTH_IVAR_TWOMASS_J      float32                      1 / mag2 Inverse variance of ABSMAG00_SYNTH_TWOMASS_J.
         ABSMAG01_SDSS_U [4]_      float32                           mag Absolute magnitude in SDSS *u*-band band-shifted to z=0.1 (h=1.0).
         ABSMAG01_IVAR_SDSS_U      float32                      1 / mag2 Inverse variance of ABSMAG01_SDSS_U.
        ABSMAG01_SYNTH_SDSS_U      float32                           mag Synthesized absolute magnitude in SDSS *u*-band band-shifted to z=0.1 (h=1.0).
   ABSMAG01_SYNTH_IVAR_SDSS_U      float32                      1 / mag2 Inverse variance of ABSMAG01_SYNTH_SDSS_U.
         ABSMAG01_SDSS_G [4]_      float32                           mag Like ABSMAG01_SDSS_U but for SDSS *g*-band.
         ABSMAG01_IVAR_SDSS_G      float32                      1 / mag2 Like ABSMAG01_IVAR_SDSS_U but for SDSS *g*-band.
        ABSMAG01_SYNTH_SDSS_G      float32                           mag Like ABSMAG01_SYNTH_SDSS_U but for SDSS *g*-band.
   ABSMAG01_SYNTH_IVAR_SDSS_G      float32                      1 / mag2 Like ABSMAG01_SYNTH_IVAR_SDSS_U but for SDSS *g*-band.
         ABSMAG01_SDSS_R [4]_      float32                           mag Like ABSMAG01_SDSS_U but for SDSS *r*-band.
         ABSMAG01_IVAR_SDSS_R      float32                      1 / mag2 Like ABSMAG01_IVAR_SDSS_U but for SDSS *r*-band.
        ABSMAG01_SYNTH_SDSS_R      float32                           mag Like ABSMAG01_SYNTH_SDSS_U but for SDSS *r*-band.
   ABSMAG01_SYNTH_IVAR_SDSS_R      float32                      1 / mag2 Like ABSMAG01_SYNTH_IVAR_SDSS_U but for SDSS *r*-band.
         ABSMAG01_SDSS_I [4]_      float32                           mag Like ABSMAG01_SDSS_U but for SDSS *i*-band.
         ABSMAG01_IVAR_SDSS_I      float32                      1 / mag2 Like ABSMAG01_IVAR_SDSS_U but for SDSS *i*-band.
        ABSMAG01_SYNTH_SDSS_I      float32                           mag Like ABSMAG01_SYNTH_SDSS_U but for SDSS *i*-band.
   ABSMAG01_SYNTH_IVAR_SDSS_I      float32                      1 / mag2 Like ABSMAG01_SYNTH_IVAR_SDSS_U but for SDSS *i*-band.
         ABSMAG01_SDSS_Z [4]_      float32                           mag Like ABSMAG01_SDSS_U but for SDSS *z*-band.
         ABSMAG01_IVAR_SDSS_Z      float32                      1 / mag2 Like ABSMAG01_IVAR_SDSS_U but for SDSS *z*-band.
        ABSMAG01_SYNTH_SDSS_Z      float32                           mag Like ABSMAG01_SYNTH_SDSS_U but for SDSS *z*-band.
   ABSMAG01_SYNTH_IVAR_SDSS_Z      float32                      1 / mag2 Like ABSMAG01_SYNTH_IVAR_SDSS_U but for SDSS *z*-band.
             ABSMAG01_W1 [4]_      float32                           mag Absolute magnitude in WISE *W1*-band band-shifted to z=0.1 (h=1.0).
             ABSMAG01_IVAR_W1      float32                      1 / mag2 Inverse variance of ABSMAG01_W1.
            ABSMAG01_SYNTH_W1      float32                           mag Synthesized absolute magnitude in WISE *W1*-band band-shifted to z=0.1 (h=1.0).
       ABSMAG01_SYNTH_IVAR_W1      float32                      1 / mag2 Inverse variance of ABSMAG01_SYNTH_W1.
                    KCORR00_U      float32                           mag K-correction used to derive ABSMAG00_U band-shifted to z=0.0.
                    KCORR00_B      float32                           mag Like KCORR00_U but for Johnson/Cousins *B*-band.
                    KCORR00_V      float32                           mag Like KCORR00_U but for Johnson/Cousins *V*-band.
            KCORR00_TWOMASS_J      float32                           mag K-correction used to derive ABSMAG00_TWOMASS_J band-shifted to z=0.0.
               KCORR01_SDSS_U      float32                           mag K-correction used to derive ABSMAG01_SDSS_U band-shifted to z=0.1.
               KCORR01_SDSS_G      float32                           mag Like KCORR01_SDSS_U but for SDSS *g*-band.
               KCORR01_SDSS_R      float32                           mag Like KCORR01_SDSS_U but for SDSS *r*-band.
               KCORR01_SDSS_I      float32                           mag Like KCORR01_SDSS_U but for SDSS *i*-band.
               KCORR01_SDSS_Z      float32                           mag Like KCORR01_SDSS_U but for SDSS *z*-band.
                   KCORR01_W1      float32                           mag K-correction used to derive ABSMAG01_W1 band-shifted to z=0.1.
       KCORR00_OBSBAND_U [4]_      int16                                 Index of the observed-frame bandpass used to derive ABSMAG00_U.
            KCORR00_OBSBAND_B      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG00_B.
            KCORR00_OBSBAND_V      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG00_V.
    KCORR00_OBSBAND_TWOMASS_J      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG00_TWOMASS_J.
       KCORR01_OBSBAND_SDSS_U      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG01_SDSS_U.
       KCORR01_OBSBAND_SDSS_G      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG01_SDSS_G.
       KCORR01_OBSBAND_SDSS_R      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG01_SDSS_R.
       KCORR01_OBSBAND_SDSS_I      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG01_SDSS_I.
       KCORR01_OBSBAND_SDSS_Z      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG01_SDSS_Z.
           KCORR01_OBSBAND_W1      int16                                 Like KCORR00_OBSBAND_U but for ABSMAG01_W1.
                  LOGLNU_1500      float32            1e-28 erg / (Hz s) Monochromatic luminosity at 1500 A in the rest frame (h=1.0).
             LOGLNU_1500_IVAR      float32           1e+56 Hz2 s2 / erg2 Inverse variance of LOGLNU_1500.
                  LOGLNU_2800      float32            1e-28 erg / (Hz s) Monochromatic luminosity at 2800 A in the rest frame (h=1.0).
             LOGLNU_2800_IVAR      float32           1e+56 Hz2 s2 / erg2 Inverse variance of LOGLNU_2800.
                    LOGL_1450      float32                     1e10 Lsun Integrated luminosity at 1450 A in the rest frame (h=1.0).
               LOGL_1450_IVAR      float32                 1e-20 / Lsun2 Inverse variance of LOGL_1450.
                    LOGL_1700      float32                     1e10 Lsun Integrated luminosity at 1700 A in the rest frame (h=1.0).
               LOGL_1700_IVAR      float32                 1e-20 / Lsun2 Inverse variance of LOGL_1700.
                    LOGL_3000      float32                     1e10 Lsun Integrated luminosity at 3000 A in the rest frame (h=1.0).
               LOGL_3000_IVAR      float32                 1e-20 / Lsun2 Inverse variance of LOGL_3000.
                    LOGL_5100      float32                     1e10 Lsun Integrated luminosity at 5100 A in the rest frame (h=1.0).
               LOGL_5100_IVAR      float32                 1e-20 / Lsun2 Inverse variance of LOGL_5100.
               FLYA_1215_CONT      float32  1e-17 erg / (Angstrom cm2 s) Continuum flux at 1215.67 A in the rest frame.
          FLYA_1215_CONT_IVAR      float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of FLYA_1215_CONT.
               FOII_3727_CONT      float32  1e-17 erg / (Angstrom cm2 s) Continuum flux at 3728.483 A in the rest frame.
          FOII_3727_CONT_IVAR      float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of FOII_3727_CONT.
                  FHBETA_CONT      float32  1e-17 erg / (Angstrom cm2 s) Continuum flux at 4862.71 A in the rest frame.
             FHBETA_CONT_IVAR      float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of FHBETA_CONT.
              FOIII_5007_CONT      float32  1e-17 erg / (Angstrom cm2 s) Continuum flux at 5008.239 A in the rest frame.
         FOIII_5007_CONT_IVAR      float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of FOIII_5007_CONT.
                 FHALPHA_CONT      float32  1e-17 erg / (Angstrom cm2 s) Continuum flux at 6564.6 A in the rest frame.
            FHALPHA_CONT_IVAR      float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of FHALPHA_CONT.
                        COEFF   float32[5]  1e-17 erg / (Angstrom cm2 s) Stellar continuum coefficients.
                        VDISP      float32                        km / s Stellar velocity dispersion.
                   VDISP_IVAR      float32                      s2 / km2 Inverse variance of VDISP.
                         TAUV      float32                               *V*-band dust optical depth of the integrated stellar population.
                    TAUV_IVAR      float32                               Inverse variance of TAUV.
                   DUST_SLOPE      float32                               Power-law slope of the dust attenuation curve; see :ref:`dust slope notes`.
              DUST_SLOPE_IVAR      float32                               Inverse variance of DUST_SLOPE; zero if it is fixed (the default).
                          AGE      float32                           Gyr Light-weighted age (at rest-frame 5500 Angstrom).
                     AGE_IVAR      float32                      1 / Gyr2 Inverse variance of AGE.
                        ZZSUN      float32                               Logarithmic stellar metallicity relative to solar.
                   ZZSUN_IVAR      float32                               Inverse variance of ZZSUN.
                     LOGMSTAR      float32                          Msun Logarithmic stellar mass (h=1.0, Chabrier 2003 IMF).
                LOGMSTAR_IVAR      float32                     1 / Msun2 Inverse variance of LOGMSTAR.
                          SFR      float32                     Msun / yr Star formation rate averaged over the last 100 Myr (h=1.0, Chabrier 2003 IMF).
                     SFR_IVAR      float32                   yr2 / Msun2 Inverse variance of SFR.
                       DN4000      float32                               Narrow 4000-A break index (Balogh et al. 1999) of the emission-line subtracted spectrum.
                   DN4000_OBS      float32                               Narrow 4000-A break index of the observed spectrum.
                  DN4000_IVAR      float32                               Inverse variance of DN4000_OBS and of DN4000.
                 DN4000_MODEL      float32                               Narrow 4000-A break index of the best-fitting continuum model.
            DN4000_MODEL_IVAR      float32                               Inverse variance of DN4000_MODEL.
============================= ============ ============================= ============================================

HDU03
-----

EXTNAME = FASTSPEC

Emission-line and other spectroscopic measurements. See
:ref:`Uncertainties<uncertainty notes>` for how the inverse variances are
estimated.

Required Header Keywords
~~~~~~~~~~~~~~~~~~~~~~~~

.. dropdown:: Required Header Keywords Table
    :open:

    .. rst-class:: keywords

    ======== ================ ==== ==============================================
    KEY      Example Value    Type Comment
    ======== ================ ==== ==============================================
    NAXIS1   3115             int  length of dimension 1
    NAXIS2   338              int  length of dimension 2
    CHECKSUM WLDnaKDlWKDlaKDl str  HDU checksum updated 2022-08-03T14:25:08
    DATASUM  756558178        str  data unit checksum updated 2022-08-03T14:25:08
    ======== ================ ==== ==============================================

Required Data Table Columns
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. rst-class:: columns

============================ ============ ============================= ============================================
 Name                        Type         Units                         Description
============================ ============ ============================= ============================================
                    TARGETID        int64                               Unique target ID.
                 SURVEY [1]_       bytes3                               Survey name.
                PROGRAM [1]_       bytes6                               Program name.
                HEALPIX [1]_        int32                               Healpixel number.
                 TILEID [2]_        int32                               Tile ID number.
                  NIGHT [2]_        int32                               Night of observation.
                  FIBER [2]_        int32                               Fiber number.
                  EXPID [3]_        int32                               Exposure ID number.
                       SNR_B      float32                               Median signal-to-noise ratio per pixel in the *b* camera.
                       SNR_R      float32                               Like SNR_B but in the *r* camera.
                       SNR_Z      float32                               Like SNR_B but in the *z* camera.
          DELTA_SMOOTHCHI2_B      float32                               Decrease in chi-squared from adding the smooth continuum in the *b* camera, over the pixels used to fit it.
          DELTA_SMOOTHCHI2_R      float32                               Like DELTA_SMOOTHCHI2_B but in the *r* camera.
          DELTA_SMOOTHCHI2_Z      float32                               Like DELTA_SMOOTHCHI2_B but in the *z* camera.
          DELTA_SMOOTHNDOF_B        int32                               Number of free parameters of the smooth continuum in the *b* camera.
          DELTA_SMOOTHNDOF_R        int32                               Like DELTA_SMOOTHNDOF_B but in the *r* camera.
          DELTA_SMOOTHNDOF_Z        int32                               Like DELTA_SMOOTHNDOF_B but in the *z* camera.
                 SMOOTHRMS_B      float32                       percent RMS of the smooth continuum relative to the median stellar continuum in the *b* camera.
                 SMOOTHRMS_R      float32                       percent Like SMOOTHRMS_B but in the *r* camera.
                 SMOOTHRMS_Z      float32                       percent Like SMOOTHRMS_B but in the *z* camera.
          SMOOTHKNOTS_B [9]_      float32                      Angstrom Observed-frame wavelengths of the smooth-continuum spline knots in the *b* camera, padded with zeros.
          SMOOTHKNOTS_R [9]_      float32                      Angstrom Like SMOOTHKNOTS_B but in the *r* camera.
          SMOOTHKNOTS_Z [9]_      float32                      Angstrom Like SMOOTHKNOTS_B but in the *z* camera.
          SMOOTHCOEFF_B [9]_      float32  1e-17 erg / (Angstrom cm2 s) Coefficients of the smooth-continuum spline in the *b* camera, padded with zeros.
          SMOOTHCOEFF_R [9]_      float32  1e-17 erg / (Angstrom cm2 s) Like SMOOTHCOEFF_B but in the *r* camera.
          SMOOTHCOEFF_Z [9]_      float32  1e-17 erg / (Angstrom cm2 s) Like SMOOTHCOEFF_B but in the *z* camera.
                    APERCORR      float32                               Median aperture correction factor.
                  APERCORR_G      float32                               Aperture correction factor measured in the *g*-band.
                  APERCORR_R      float32                               Like APERCORR_G but measured in the *r*-band.
                  APERCORR_Z      float32                               Like APERCORR_G but measured in the *z*-band.
               INIT_SIGMA_UV      float32                        km / s Initial line width for the rest-frame UV emission lines.
           INIT_SIGMA_NARROW      float32                        km / s Like INIT_SIGMA_UV but for the narrow (forbidden and Balmer) emission lines.
           INIT_SIGMA_BALMER      float32                        km / s Like INIT_SIGMA_UV but for the broad Balmer emission lines.
              INIT_VSHIFT_UV      float32                        km / s Initial velocity shift for the UV emission lines.
          INIT_VSHIFT_NARROW      float32                        km / s Like INIT_VSHIFT_UV but for the narrow (forbidden and Balmer) emission lines.
          INIT_VSHIFT_BALMER      float32                        km / s Like INIT_VSHIFT_UV but for the broad Balmer emission lines.
              DELTA_LINECHI2      float32                               Decrease in chi-squared from adding broad Balmer lines.
              DELTA_LINENDOF        int32                               Number of additional free parameters with broad Balmer lines.
                   BROAD_SNR      float32                               Signal-to-noise ratio per pixel in the test for broad Balmer lines, even if they are rejected.
              DELTA_KINECHI2      float32                               Decrease in chi-squared from relaxing the kinematic constraints.
              DELTA_KINENDOF        int32                               Number of additional free parameters with relaxed kinematic constraints.
         DELTA_WINGCHI2 [7]_      float32                               Decrease in chi-squared from adding the [OIII] wings.
         DELTA_WINGNDOF [7]_        int32                               Number of additional free parameters with the [OIII] wings; zero if not tried.
               WING_SNR [7]_      float32                               Signal-to-noise ratio per pixel in the test for [OIII] wings, even if they are rejected.
    MGII_DOUBLET_RATIO [10]_      float32                               MgII 2796 / 2803 amplitude ratio.
     MGII_DOUBLET_RATIO_IVAR      float32                               Inverse variance of MGII_DOUBLET_RATIO.
     NEV_DOUBLET_RATIO [10]_      float32                               [NeV] 3346 / 3426 amplitude ratio.
      NEV_DOUBLET_RATIO_IVAR      float32                               Inverse variance of NEV_DOUBLET_RATIO.
     OII_DOUBLET_RATIO [10]_      float32                               [OII] 3726 / 3729 amplitude ratio.
      OII_DOUBLET_RATIO_IVAR      float32                               Inverse variance of OII_DOUBLET_RATIO.
   NEIII_DOUBLET_RATIO [10]_      float32                               [NeIII] 3968 / 3869 amplitude ratio.
    NEIII_DOUBLET_RATIO_IVAR      float32                               Inverse variance of NEIII_DOUBLET_RATIO.
    OIII_DOUBLET_RATIO [10]_      float32                               [OIII] 4959 / 5007 amplitude ratio.
     OIII_DOUBLET_RATIO_IVAR      float32                               Inverse variance of OIII_DOUBLET_RATIO.
OIII_DOUBLET_RATIO_WING [7]_      float32                               Like OIII_DOUBLET_RATIO but for the wings.
OIII_DOUBLET_RATIO_WING_IVAR      float32                               Inverse variance of OIII_DOUBLET_RATIO_WING.
      OI_DOUBLET_RATIO [10]_      float32                               [OI] 6364 / 6300 amplitude ratio.
       OI_DOUBLET_RATIO_IVAR      float32                               Inverse variance of OI_DOUBLET_RATIO.
     NII_DOUBLET_RATIO [10]_      float32                               [NII] 6548 / 6584 amplitude ratio.
      NII_DOUBLET_RATIO_IVAR      float32                               Inverse variance of NII_DOUBLET_RATIO.
     SII_DOUBLET_RATIO [10]_      float32                               [SII] 6731 / 6716 amplitude ratio.
      SII_DOUBLET_RATIO_IVAR      float32                               Inverse variance of SII_DOUBLET_RATIO.
  OIIRED_DOUBLET_RATIO [10]_      float32                               [OII] 7330 / 7320 amplitude ratio.
   OIIRED_DOUBLET_RATIO_IVAR      float32                               Inverse variance of OIIRED_DOUBLET_RATIO.
   ARIII_DOUBLET_RATIO [10]_      float32                               [ArIII] 7751 / 7135 amplitude ratio.
    ARIII_DOUBLET_RATIO_IVAR      float32                               Inverse variance of ARIII_DOUBLET_RATIO.
      LINENAME_MODELAMP [6]_      float32  1e-17 erg / (Angstrom cm2 s) Model emission-line amplitude, before convolution with the resolution matrix.
           LINENAME_AMP [6]_      float32  1e-17 erg / (Angstrom cm2 s) Observed emission-line amplitude.
      LINENAME_AMP_IVAR [6]_      float32 1e+34 Angstrom2 cm4 s2 / erg2 Inverse variance of LINENAME_AMP.
          LINENAME_FLUX [6]_      float32           1e-17 erg / (cm2 s) Gaussian-integrated emission-line flux.
     LINENAME_FLUX_IVAR [6]_      float32           1e+34 cm4 s2 / erg2 Inverse variance of LINENAME_FLUX.
       LINENAME_BOXFLUX [6]_      float32           1e-17 erg / (cm2 s) Boxcar-integrated emission-line flux.
  LINENAME_BOXFLUX_IVAR [6]_      float32           1e+34 cm4 s2 / erg2 Inverse variance of LINENAME_BOXFLUX.
        LINENAME_VSHIFT [6]_      float32                        km / s Rest-frame velocity shift relative to Z.
   LINENAME_VSHIFT_IVAR [6]_      float32                      s2 / km2 Inverse variance of LINENAME_VSHIFT.
         LINENAME_SIGMA [6]_      float32                        km / s Gaussian emission-line width, before convolution with the resolution matrix.
    LINENAME_SIGMA_IVAR [6]_      float32                      s2 / km2 Inverse variance of LINENAME_SIGMA.
          LINENAME_CONT [6]_      float32  1e-17 erg / (Angstrom cm2 s) Continuum flux at line center.
     LINENAME_CONT_IVAR [6]_      float32 1e+34 Angstrom2 cm4 s2 / erg2 Inverse variance of LINENAME_CONT.
            LINENAME_EW [6]_      float32                      Angstrom Rest-frame emission-line equivalent width.
       LINENAME_EW_IVAR [6]_      float32                 1 / Angstrom2 Inverse variance of LINENAME_EW.
          LINENAME_CHI2 [6]_      float32                               Chi-squared of the line fit.
          LINENAME_NPIX [6]_        int32                               Number of unmasked pixels attributed to the emission line.
============================ ============ ============================= ============================================

HDU04
-----

EXTNAME = MODELS

Best-fitting model spectra (corrected for Galactic extinction).

.. note::

   Starting with version 4.0.0, this extension is only written if
   ``--write-models`` is used. See :ref:`Model Spectra<model spectra>` for how to
   build the models from the other extensions.

Required Header Keywords
~~~~~~~~~~~~~~~~~~~~~~~~

.. dropdown:: Required Header Keywords Table
    :open:

    .. rst-class:: keywords

    ======== ============================ ===== ==============================================
    KEY      Example Value                Type  Comment
    ======== ============================ ===== ==============================================
    NAXIS1   7781                         int   number of pixels
    NAXIS2   3                            int   number of models
    NAXIS3   338                          int   number of objects
    BUNIT    10**-17 erg/(s cm2 Angstrom) str   flux unit
    CUNIT1   Angstrom                     str   wavelength unit
    CTYPE1   WAVE                         str   type of axis
    CRVAL1   3600.0                       float wavelength of pixel CRPIX1 (Angstrom)
    CRPIX1   0                            int   0-indexed pixel number corresponding to CRVAL1
    CDELT1   0.8                          float pixel size (Angstrom)
    DC-FLAG  0                            int   0 = linear wavelength vector
    AIRORVAC vac                          str   wavelengths in vacuum (vac)
    CHECKSUM Q9eTT8bTQ8bTQ8bT             str   HDU checksum updated 2022-08-03T14:25:08
    DATASUM  3074907107                   str   data unit checksum updated 2022-08-03T14:25:08
    ======== ============================ ===== ==============================================

Data: FITS image [float32, 7781x3x338]

.. [1] Only for healpix coadds.

.. [2] Only for cumulative, per-night, and per-exposure tile-based coadds.

.. [3] Only for per-exposure tile-based coadds.

.. [4] See :ref:`Absolute Magnitudes and K-corrections<absmag notes>`.

.. [5] Only for Commissioning and Survey Validation targets.

.. [6] ``LINENAME`` is the name of each line, e.g., ``HALPHA_FLUX``; see
       :ref:`Emission Lines<emission line notes>`.

.. [7] See :ref:`Multiple Components<multiple components notes>`.

.. [8] See :ref:`Fit Statistics<fit statistics notes>`.

.. [9] The number of knots depends on ``SMKNOTS``, so catalogs with different knot
       spacings cannot be merged. There are two more coefficients than knots, and
       both are zero if the camera has no smooth continuum. See
       :func:`fastspecfit.continuum.eval_smooth_continuum`.

.. [10] See :ref:`Doublet Ratios<doublet ratio notes>`.

.. [11] See :ref:`Photometry Used in the Fit<photometry cuts notes>`.

Notes
=====

.. _emission line notes:

Emission Lines
--------------

The default line list has 48 lines, including two blends (``SILIV_OIV_1399`` and
``CIII_SILIII_1908``) which are each fitted as a single line:

* **Broad UV lines:** LYALPHA, NV_1240, SILIV_OIV_1399, CIV_1549, ALIII_1857,
  CIII_SILIII_1908, MGII_2796, and MGII_2803.
* **Narrow lines:** NEV_3346, NEV_3426, OII_3726, OII_3729, NEIII_3869, H8,
  NEIII_3968, HEPSILON, HDELTA, HGAMMA, OIII_4363, HEI_4471, HEII_4686, HBETA,
  OIII_4959, OIII_5007, NII_5755, HEI_5876, OI_6300, SIII_6312, OI_6364, NII_6548,
  HALPHA, NII_6584, HEI_6678, SII_6716, SII_6731, HEI_7065, ARIII_7135, OII_7320,
  OII_7330, ARIII_7751, SIII_9069, and SIII_9532.
* **Broad Balmer lines:** H8_BROAD, HEPSILON_BROAD, HDELTA_BROAD, HGAMMA_BROAD,
  HBETA_BROAD, and HALPHA_BROAD.

It also has optional :ref:`wings<multiple components notes>` of the [OIII] doublet,
OIII_4959_WING and OIII_5007_WING.

The lines and their constraints are set in ``emline-constraints.yaml``; use
``--constraintsfile`` to choose a different list, such as the one for HII regions
(``emline-constraints-hii.yaml``). If a list needs more columns than FITS allows
(999), the weaker lines are written to a ``MORELINES`` extension, which
``read_fastspecfit`` merges with ``FASTSPEC``.

By default, each line is one Gaussian, except for the Balmer lines, which can also
have a broad component, and [OIII] 4959,5007, which can have wings. See
:ref:`Customizing the Emission Lines<custom line list>` to add more.

**Broad Balmer lines.** These are only kept if they improve the fit at 4 sigma, i.e.,
if DELTA_LINECHI2 is larger than 26.8 for five additional parameters or 19.3 for two;
if BROAD_SNR is larger than 2.5; and if they are broader than 250 km/s and than the
narrow lines. Otherwise, their amplitudes and fluxes are zero.

**Line centers.** The observed-frame line center is
``restwave * (1 + Z) * (1 + LINENAME_VSHIFT / c)``, where ``restwave`` is the
vacuum wavelength in ``emlines.ecsv``.

**Undetected lines.** Weak priors keep the velocity shifts and widths of undetected
lines near typical values, so these columns (and their inverse variances) are only
meaningful for well-detected lines. The ``n``-sigma upper limit on the flux is
``n / sqrt(LINENAME_FLUX_IVAR)``, not including systematic errors in the continuum.
For a line which was not fitted (e.g., a broad Balmer line in an object without
broad lines), or to assume a different width, use
:func:`fastspecfit.emlines.line_flux_error`.

**Uncertainties.** The inverse variances include the noise in the spectrum, but not
errors in the continuum model. For most undetected lines, these errors increase the
scatter in the flux by only about 10%. In galaxies, HEII_4686 has more significantly
negative measurements (below -5 sigma) than positive ones, so inspect the spectra of any
detections. The uncertainties also do not include the :ref:`flux-calibration uncertainty<flux calibration notes>`,
which is important for the ratios of widely separated lines.

**Negative lines.** Amplitudes, fluxes, and equivalent widths can be negative, so
the measurements of undetected lines scatter around zero and can be averaged
without bias. Apply a signal-to-noise ratio cut before taking a logarithm. A
significantly negative line usually indicates absorption or a problem with the
continuum model, and can affect nearby blended lines (e.g., the broad UV lines of
QSOs). To require non-negative amplitudes, set ``allow_negative: false`` in the
constraints file.

**Lya and NV 1240.** NV 1240 is on the red wing of Lya, so the two lines share the
same velocity shift and width. Their fluxes are correlated, and depend on the shape
of the Lya line, which is modeled as a single Gaussian.

**Equivalent widths.** ``LINENAME_EW`` has the same sign as the flux, and is only
measured where the continuum (``LINENAME_CONT``) is positive with a signal-to-noise
ratio of at least one; otherwise, it and its inverse variance are zero. Select
measurements with ``LINENAME_EW_IVAR > 0``. The lines which are missing tend to have
the largest equivalent widths (e.g., 8% of the well-detected [OII] 3729 lines in a
test sample), so use the flux and continuum to define samples of faint emission-line
galaxies.

**Line moments.** Starting with version 4.2.0, the moments are only measured if there is
a ``moments`` section in the constraints file; there is an example in the comments of
the default file. For each label, e.g., ``HBETA``, the columns are ``HBETA_MOMENT1``, the
first moment (in Angstroms) of the continuum-subtracted flux within 5 sigma of the line
center, and ``HBETA_MOMENT2`` and ``HBETA_MOMENT3``, the second and third moments relative
to the first, and their inverse variances. The moments are not corrected for the instrumental resolution, and are divided by the net flux within 5
sigma of the line center. Only use them for well-detected lines, because they diverge
when the net flux is close to zero, where their inverse variances are also not
reliable. The second moment can be negative due to noise, even for lines with a flux
signal-to-noise ratio of 10.

.. _multiple components notes:

Multiple Components
-------------------

The [OIII] 4959,5007 doublet can have a second, optional component, or *wing*, to model
the asymmetric profiles of galaxies with outflows. The wing can be on either side of the
original component, or *core*. The narrower of the two components in the test is always
the core, although their widths can still change in the final fit. First we choose whether
the object has broad Balmer lines, so the wing cannot change that decision. We then test
the wing by fitting only the doublet, if the signal-to-noise ratio of the core is larger
than 2.5. It is only kept if it improves the fit at 4 sigma and its own signal-to-noise
ratio is larger than 2.5. Most galaxies do not have a wing.

These are the new columns:

* **Each component** has the same columns as any other line, with a suffix, e.g.,
  ``OIII_5007_WING_FLUX``. They are zero if the wing is not needed.
* ``DELTA_WINGCHI2`` and ``DELTA_WINGNDOF`` are the decrease in chi-squared from adding
  the wing and the number of additional free parameters, and ``WING_SNR`` is the
  signal-to-noise ratio of its best-detected line. They are also written if the wing is
  rejected, and are zero if it was not tried. Like ``BROAD_SNR``, ``WING_SNR`` is the
  observed amplitude divided by the scatter of the surrounding residuals, per pixel.

When using these columns, note that:

* **Total flux.** If there is a wing, ``OIII_5007_FLUX`` is only the flux of the core. For
  the total flux of the line, add ``OIII_5007_WING_FLUX``, which is zero for the other
  objects. The same is true of the equivalent widths.
* The core and wing fluxes are strongly correlated, so the uncertainty of their sum is
  much smaller (typically by a factor of three) than if they were independent.
* The wing is not included in the line mask, so the smooth continuum can absorb part of
  the broadest ones. Compared with masking them, the median flux is 3% lower for widths
  (sigma) of 500-800 km/s and 14% lower above 800 km/s, but can be a factor of two lower.
* If there is a wing, the [OIII] doublet has its own velocity shift and width, instead of
  sharing those of the other forbidden lines.
* The wing is not included in the average ``NARROW``, ``BROAD``, and ``UV`` velocity shifts
  and widths, nor in the ``INIT`` columns.

A :ref:`custom line list<custom line list>` can have other components and optional
groups. The names of their columns depend on the name of the group, e.g.,
``DELTA_SII_WINGCHI2``, ``DELTA_SII_WINGNDOF``, and ``SII_WING_SNR`` for ``sii_wing``.

The ``combined`` section of a custom line list measures the sum of several components,
with uncertainties which include their correlations. For the label ``OIII_5007_TOTAL``,
the columns are ``OIII_5007_TOTAL_FLUX``, the total flux; ``OIII_5007_TOTAL_VSHIFT``, the
flux-weighted velocity shift; ``OIII_5007_TOTAL_FWHM``, the full width at half maximum of
the summed profile, corrected for the instrumental resolution; and their inverse
variances. The FWHM mostly depends on the core, so it does not measure the width of an
outflow. There are examples in the comments of the default file.

.. _doublet ratio notes:

Doublet Ratios
--------------

The two lines of a doublet always have the same velocity shift and width. Their
ratio is either fixed at its theoretical value or fitted within the given range:

====================== =================== ===================
Column                 Amplitude Ratio     Value
====================== =================== ===================
MGII_DOUBLET_RATIO     MgII 2796 / 2803    1.504 (fixed)
NEV_DOUBLET_RATIO      [NeV] 3346 / 3426   0.379 (fixed)
OII_DOUBLET_RATIO      [OII] 3726 / 3729   0-2 (fitted)
NEIII_DOUBLET_RATIO    [NeIII] 3968 / 3869 0.296 (fixed)
OIII_DOUBLET_RATIO     [OIII] 4959 / 5007  0.337 (fixed)
OI_DOUBLET_RATIO       [OI] 6364 / 6300    0.316 (fixed)
NII_DOUBLET_RATIO      [NII] 6548 / 6584   0.330 (fixed)
SII_DOUBLET_RATIO      [SII] 6731 / 6716   0-2 (fitted)
OIIRED_DOUBLET_RATIO   [OII] 7330 / 7320   0.816 (fixed)
ARIII_DOUBLET_RATIO    [ArIII] 7751 / 7135 0.218 (fixed)
====================== =================== ===================

These are ratios of the model amplitudes. To get the flux ratio, multiply by the
ratio of the wavelengths, in the same order. The inverse variance of a fixed ratio
is zero. The HII-region list fits the MgII, [NII], [OIII], and [OII] 7320,30 ratios,
using the same definitions.

.. _absmag notes:

Absolute Magnitudes and K-corrections
-------------------------------------

Each absolute magnitude is based on the observed bandpass which is nearest in
wavelength to the band-shifted rest-frame bandpass, using only photometry with a
signal-to-noise ratio of at least two which was not excluded from the fit (see
:ref:`below<photometry cuts notes>`). If there is none, the absolute magnitude is
synthesized from the best-fitting model and its inverse variance is zero.

``KCORR*_OBSBAND_*`` is the index of the observed bandpass, in the same order as the
``FLUX_SYNTH_PHOTMODEL_*`` columns, or -1 if the absolute magnitude was synthesized
or there is no fit:

* DR9: 0-6 are *g*, *r*, *z*, *W1*, *W2*, *W3*, and *W4*.
* DR10 and DR11: 0-7 are *g*, *r*, *i*, *z*, *W1*, *W2*, *W3*, and *W4*.

Two effects to be aware of:

* The K-correction includes the observed color of the galaxy, so it can change
  abruptly at the redshift where the bandpass changes (e.g., from *r* to *z* at
  z~0.4 for KCORR01_SDSS_R).
* If the nearest bandpasses have low signal-to-noise ratios, a much more distant one
  can be used (e.g., *W3* or *z* for ABSMAG01_W1), and the result depends strongly on
  the model.

.. _photometry cuts notes:

Photometry Used in the Fit
--------------------------

``FRACFLUX_*`` is the flux from other sources at the position of an object, weighted by
its profile, relative to the flux of the object itself (from Tractor). Large values are
common in the infrared because of the poor angular resolution of WISE. By default, these
bandpasses are not fit:

* *W1* and *W2* if FRACFLUX is 1 or larger.
* *W3* and *W4* if FRACFLUX is 0.5 or larger.

There is no limit in the optical. The limits are set by ``max_fracflux`` in the
:ref:`photometry file<fastspec external photometry>`. ``FLUX_*`` and ``FLUX_IVAR_*`` do
not depend on them.

PHOT_FITBITS records which bandpasses were fit, with one bit for each. The number of bits
which are set is NDATA_PHOT. The bits are in the same order as the
``FLUX_SYNTH_PHOTMODEL_*`` columns, so they depend on the data release:

=========== === === === === === === === ===
Bit         0   1   2   3   4   5   6   7
Value       1   2   4   8   16  32  64  128
=========== === === === === === === === ===
DR9         *g* *r* *z* W1  W2  W3  W4
DR10, DR11  *g* *r* *i* *z* W1  W2  W3  W4
=========== === === === === === === === ===

For example:

============ ============ =====================================================
PHOT_FITBITS Data release Bandpasses which were fit
============ ============ =====================================================
127          DR9          All of them (1 + 2 + 4 + 8 + 16 + 32 + 64).
63           DR9          All except *W4*.
31           DR9          *g*, *r*, *z*, *W1*, and *W2*.
7            DR9          Only *g*, *r*, and *z*.
251          DR11         All except *i*, e.g., an object in the north.
0            Any          None, e.g., with ``--ignore-photometry``.
============ ============ =====================================================

Use ``unpack_fitbits`` to unpack the bitmask of one object or a full catalog. For example,
to select the objects for which both *W1* and *W2* were fit::

   from fastspecfit.io import read_fastspecfit
   from fastspecfit.photometry import Photometry, unpack_fitbits

   cat = read_fastspecfit('fastspec.fits')
   fit = unpack_fitbits(cat.specphot['PHOT_FITBITS'], Photometry().bands)
   specphot = cat.specphot[fit['W1'] & fit['W2']]

``Photometry()`` is for DR9; otherwise, give it the name of the photometry file.

To find out why a bandpass was not fit, use the first line which applies:

======================================= =============================================
Condition                               Reason
======================================= =============================================
``FLUX_IVAR_*`` is zero                 There are no data.
PHOT_FITBITS is zero                    No photometry was fit.
False in ``bands_to_fit``               Ignored for all objects (not in the default
                                        photometry files).
None of the above                       Excluded because of its FRACFLUX.
======================================= =============================================

.. _uncertainty notes:

Uncertainties
-------------

Most uncertainties are half of the central 68% range (16th to 84th percentile) of
the Monte Carlo realizations, which is insensitive to outliers. The exceptions are:

* The standard deviation is used for TAUV, DUST_SLOPE, AGE, and SFR, which can pile
  up near a limit, and for any parameter which is exactly at a bound in more than about
  16% of the realizations.
* DN4000_IVAR and ``ABSMAG*_IVAR_*`` (but not ``ABSMAG*_SYNTH_IVAR_*``) are
  propagated from the measurement uncertainties.

**An inverse variance of zero** means that the quantity was not measured, that its
uncertainty could not be determined (e.g., it was fixed, or there were no Monte
Carlo realizations), or, for ``ABSMAG*_IVAR_*``, that it was synthesized.

**Minimum uncertainties** (``fastspecfit.modes.MIN_SIGMA``) are adopted for the
following parameters, since the scatter is not useful if a parameter is at a bound
in every realization:

* TAUV: 0.01
* DUST_SLOPE: 0.01
* AGE: 0.01 Gyr (the youngest template spans 0-30 Myr)
* SFR: :math:`10^{-12}` / yr times the stellar mass
* DN4000_MODEL: 0.001

.. _dust slope notes:

Slope of the Dust Attenuation Curve
-----------------------------------

The dust attenuation curve is a power law, and by default its slope is fixed at -0.7. Use
``--fit-dust-slope`` to fit for a slope between -1.3 (steep) and -0.4 (gray), which covers
the range found by `Kriek & Conroy (2013)`_ for star-forming galaxies, or
``--dust-slope-bounds`` to choose the range; equal values fix the slope at that value. The
bounds are in the SLOPEBND header keyword.

This option is experimental, so use the slopes with care:

* **Limits.** In a test sample of 1,396 targets fit with ``fastspec``, about 70% of the BGS
  galaxies and LRGs with TAUV greater than zero have the steepest allowed slope. The slope
  may be compensating for other differences between the models and the data, so do not
  interpret it without further tests.
* **Uncertainties.** Exclude slopes at either limit, since their uncertainties are often much
  too small.
* **No attenuation.** The slope is not defined if TAUV is zero, so DUST_SLOPE is -0.7 (or the
  nearest limit) and DUST_SLOPE_IVAR is zero.
* **Photometry.** With only a few bandpasses there are more free parameters than data points,
  so the slope from ``fastphot`` is often not constrained.

The slope is only free in the final fit, not when fitting for the velocity dispersion or
estimating the aperture correction.

.. _`Kriek & Conroy (2013)`: https://ui.adsabs.harvard.edu/abs/2013ApJ...775L..16K/abstract

.. _flux calibration notes:

Flux-Calibration Uncertainty
----------------------------

Errors in the flux calibration are correlated over large scales, so they do not average
down over the thousands of pixels in a spectrum. When fitting the spectrum and photometry
together, we therefore include an uncertainty in the overall slope of the spectrum: a
tilt which is linear in log-wavelength, with a one-sigma amplitude of 5% at 3600 and
9800 Angstroms and zero near 5940 Angstroms. The value is in the FLUXCAL header keyword,
and can be changed with ``--fluxcal-uncertainty``; it is zero by default in
``stackfit`` and ``fastqso``.
An error in the normalization is absorbed by APERCORR, which is therefore the product of
the aperture correction and any wavelength-independent calibration error.

* **Stellar populations.** The photometry has more influence on the overall shape of the
  model. In a test sample of BGS galaxies, the median age is lower by 0.6 Gyr and the
  median stellar mass by 0.05 dex than with no calibration uncertainty; the changes are
  much smaller for LRGs.
* **Infrared photometry.** The tilt can also absorb disagreements between the models and
  the WISE photometry, so it should not be interpreted as a measurement of the
  calibration error.
* **Missing cameras.** If there is only one camera, the tilt is mostly a change in the
  normalization of the spectrum, so use the results with care.

**Emission-line ratios.** The inverse variances of the line fluxes do not include this
uncertainty, because it is shared by all the lines and cancels for lines which are close
together. The fractional uncertainty to add in quadrature to a flux ratio is
``2 * FLUXCAL * abs(ln(wave1 / wave2)) / ln(9800 / 3600)``, at any redshift. For a value
of 5%, this is 3% for H-alpha / H-beta, 3% for [OII] 3727 / [OIII] 5007, and 0.3% for
[OIII] 5007 / H-beta. Equivalent widths are not affected.

.. _fit statistics notes:

Fit Statistics
--------------

The statistics are zero if there is no fit. NFREE_CONT includes every template, even
those with a coefficient of zero, and TAUV and DUST_SLOPE if they are fitted, but not the velocity
dispersion, which is fixed in the final fit. CHI2_CONT and CHI2_LINE are based on
different pixels, so they should not be compared with one another.

The reduced chi-squared values in earlier catalogs are:

* RCHI2 = CHI2 / NDATA_LINE
* RCHI2_LINE = CHI2_LINE / (NDATA_LINE - NFREE_LINE)
* RCHI2_CONT = CHI2_CONT / (NDATA_CONT - NFREE_CONT)
* RCHI2_PHOT = CHI2_PHOT / (NDATA_PHOT - NFREE_CONT)

If there are not more data points than free parameters, RCHI2_CONT and RCHI2_PHOT are
instead divided by the number of data points.

Differences from Earlier Versions
---------------------------------

Before version 4.2.0:

* There were no [OIII] wings, so ``OIII_5007_FLUX`` was the total flux.
* HEII_4686 had its own velocity shift and width, instead of sharing those of the other
  narrow lines, and its uncertainties were too small by about 50%. The maximum width (sigma) of the broad UV lines was 10,000 km/s, instead
  of 4500 km/s for ALIII_1857 and 6000 km/s for the others, and the priors were broader.
* Broad Balmer lines were kept if DELTA_LINECHI2 was larger than DELTA_LINENDOF, i.e.,
  only 0.8 sigma. Some of these were not real, especially broad lines which cancel the
  narrow ones. To apply the current limit to these catalogs, see the
  :ref:`emission-line notes<emission line notes>`.
* The line moments of CIV_1549, MGII_2800, HBETA, and OIII_5007 were measured by default.

Before version 4.1.0, there were no FRACFLUX or PHOT_FITBITS columns, and all the
bandpasses with data were fit. There was also no flux-calibration uncertainty, i.e.,
FLUXCAL was zero.

Before version 4.0.0:

* The line list had SILIV_1396, SILIII_1892, and CIII_1908, and did not have
  SILIV_OIV_1399, CIII_SILIII_1908, NEIII_3968, OI_6364, HEI_6678, HEI_7065, or
  ARIII_7751. HEII_4686 was fitted as a broad line.
* OIII_DOUBLET_RATIO, NII_DOUBLET_RATIO, and OIIRED_DOUBLET_RATIO were the inverse of
  the current ratios (e.g., 5007 / 4959), and the MgII ratio was fitted.
* Line amplitudes could not be negative, and the uncertainties of faint lines were
  underestimated.
* All the Monte Carlo uncertainties were based on the standard deviation, so those of
  the equivalent widths and line moments can be dominated by outliers.
* There were no minimum uncertainties, and in some catalogs TAUV is zero if its
  inverse variance is zero (see the known issues of each VAC).
* The ``LINENAME_FLUX_LIMIT`` columns had the flux limits, and the ``RCHI2*`` columns
  the reduced chi-squared values.

Through version 3.7.0, the observed-frame line center is
``restwave * (1 + Z + LINENAME_VSHIFT / c)``, so the rest-frame velocity shift is
``LINENAME_VSHIFT / (1 + Z)`` and its inverse variance is
``LINENAME_VSHIFT_IVAR * (1 + Z)**2``.

Before version 3.6.2, H8 and H8_BROAD are mislabeled as H6 and H6_BROAD.

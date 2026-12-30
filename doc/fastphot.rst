.. _fastphot datamodel:

===================
Fastphot Data Model
===================

:Summary: Broadband photometric fitting results.
:Naming Convention:
    ``fastphot-SURVEY-PROGRAM-HEALPIX.fits``, where
    ``SURVEY`` is the survey name (e.g., *main* or *sv3*), ``PROGRAM`` is the
    program name (e.g., *bright* or *dark*), and ``HEALPIX`` is the healpixel number.
:Regex: ``fastphot-(cmx|main|special|sv1|sv2|sv3)-(backup|bright|dark|other)-[0-9]+\.fits``
:File Type: FITS

.. important::

   This page documents the data model of the *current* (development) version of
   ``FastSpecFit``. The data model has evolved substantially between releases,
   so if you are working with a public value-added catalog (VAC), the columns
   described here may not match your files. Each VAC page (e.g., :ref:`Iron
   fastphot <iron fastphot vac>`, :ref:`Loa fastphot <loa fastphot vac>`) links
   to the documentation build that matches the ``FastSpecFit`` version used to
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
    SPECPROD iron             str   Spectroscopic production name
    COADDTYP healpix          str   Type of spectral coadd (healpix,cumulative,pernight,perexp)
    FITMODE  fastphot         str   Fitting mode (fastspec|fastphot|fastqso|stackfit); not present before version 4.0.0.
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
    CHECKSUM UKXHaIWHUIWHaIWH str   HDU checksum updated 2022-08-02T00:24:13
    DATASUM  0                str   data unit checksum updated 2022-08-02T00:24:13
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
    CHECKSUM iFX6iFW6iFW6iFW6 str  HDU checksum updated 2022-08-02T00:24:13
    DATASUM  1759692941       str  data unit checksum updated 2022-08-02T00:24:13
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
           TILEID_LIST    str5                List of tile IDs that went into healpix coadd.
                    RA float64            deg Right ascension from target catalog.
                   DEC float64            deg Declination from target catalog.
     COADD_FIBERSTATUS   int64                Fiber status bit.
       CMX_TARGET [4]_   int64                Commissioning (CMX) targeting bit.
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
                     Z float64                Redshift based on Redrock or QuasarNet (for QSO targets only).
                 ZWARN    int8                Redrock zwarning bit.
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
               PHOTSYS  bytes1                Photometric system (*N* or *S*).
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
       FRACFLUX_G [7]_ float32                Flux from neighboring sources relative to the flux of the object in the *g*-band.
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
    NAXIS1   335              int  length of dimension 1
    NAXIS2   338              int  length of dimension 2
    CHECKSUM PI3dSH0aPH0aPH0a str  HDU checksum updated 2022-08-02T00:24:13
    DATASUM  72956540         str  data unit checksum updated 2022-08-02T00:24:13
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
               CHI2_PHOT [6]_      float64                               Chi-squared of the stellar continuum fit to the broadband photometry.
                   NDATA_PHOT        int32                               Number of bandpasses used to compute CHI2_PHOT.
            PHOT_FITBITS [7]_        int32                               Bitmask of the bandpasses which were fit.
                   NFREE_CONT        int32                               Number of free parameters of the stellar continuum fit.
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
                 DN4000_MODEL      float32                               Narrow 4000-A break index of the best-fitting continuum model.
            DN4000_MODEL_IVAR      float32                               Inverse variance of DN4000_MODEL.
============================= ============ ============================= ============================================

.. [1] Only for healpix coadds.

.. [2] Only for cumulative, per-night, and per-exposure tile-based coadds.

.. [3] Only for per-exposure tile-based coadds.

.. [4] See :ref:`Absolute Magnitudes and K-corrections<absmag notes>`.

.. [5] Only for Commissioning and Survey Validation targets.

.. [6] See :ref:`Fit Statistics<fit statistics notes>`.

.. [7] See :ref:`Photometry Used in the Fit<photometry cuts notes>`.

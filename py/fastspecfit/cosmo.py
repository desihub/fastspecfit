"""
fastspecfit.cosmo
=================

Cosmology utilities.

"""
import numpy as np

from fastspecfit.logger import log
from fastspecfit.util import C_LIGHT

class TabulatedDESI(object):
    """Tabulated DESI fiducial cosmology for fast redshift interpolation.

    Loads tabulated :math:`E(z)` and comoving radial distance as a function
    of redshift and performs linear interpolation. The cosmology parameters
    are defined by the AbacusSummit baseline (Planck 2018 ΛCDM).

    Attributes
    ----------
    file : str
        Path to the tabulated cosmology file.
    H0 : float
        Hubble constant in km/s/Mpc.
    h : float
        Dimensionless Hubble parameter.
    hubble_time : float
        Hubble time in Gyr.

    Notes
    -----
    Redshift interpolation range is [0, 100]. Cosmology defined at
    https://github.com/abacusorg/AbacusSummit; tabulated file generated
    with https://github.com/adematti/cosmoprimo.

    Examples
    --------
    >>> cosmo = TabulatedDESI()
    >>> distance = cosmo.comoving_radial_distance([0.1, 0.2])
    >>> efunc = cosmo.efunc(0.3)

    """
    def __init__(self):
        from importlib import resources
        cosmofile = resources.files('fastspecfit').joinpath('data/desi_fiducial_cosmology.dat')
        self.file = cosmofile

        self._z, self._efunc, self._comoving_radial_distance = np.loadtxt(
            cosmofile, comments='#', usecols=None, unpack=True)

        self.H0 = 100.
        self.h = self.H0 / 100.
        self.hubble_time = 3.08567758e19 / 3.15576e16 / self.H0 # Hubble time [Gyr]


    def __repr__(self):
        return f'TabulatedDESI(file={self.file})'


    def efunc(self, z):
        r"""Return :math:`E(z) = H(z) / H_0`.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Dimensionless Hubble parameter at the given redshift(s).

        """
        z = np.asarray(z)
        mask = (z < self._z[0]) | (z > self._z[-1])
        if mask.any():
            raise ValueError('Input z outside of tabulated range.')
        return np.interp(z, self._z, self._efunc, left=None, right=None)


    def comoving_radial_distance(self, z):
        r"""Return comoving radial distance.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Comoving radial distance in :math:`\mathrm{Mpc}/h`.

        """
        z = np.asarray(z)
        mask = (z < self._z[0]) | (z > self._z[-1])
        if mask.any():
            raise ValueError('Input z outside of tabulated range.')
        return np.interp(z, self._z, self._comoving_radial_distance, left=None, right=None)


    # public interface
    def luminosity_distance(self, z):
        r"""Return luminosity distance.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Luminosity distance in :math:`\mathrm{Mpc}/h`.

        """
        return self.comoving_radial_distance(z) * (1. + z)


    def distance_modulus(self, z):
        """Return the distance modulus.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Distance modulus in magnitudes (Hogg 1999, Eq. 24).

        """
        return 5. * np.log10(self.luminosity_distance(z)) + 25.


    def universe_age(self, z):
        """Return the age of the universe at the given redshift.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Age of the universe in Gyr.

        """
        from scipy.integrate import quad

        def _agefunc(z):
            return 1. / self.efunc(z) / (1. + z)


        if np.isscalar(z):
            integ, _ =  quad(_agefunc, z, self._z[-1])
            return integ * self.hubble_time
        else:
            age = []
            for _z in z:
                integ, _ =  quad(_agefunc, _z, self._z[-1])
                age.append(integ * self.hubble_time)
            return np.array(age)


class FlatLambdaCDM(object):
    r"""Analytic flat :math:`\Lambda\mathrm{CDM}` cosmology (matter and dark
    energy only), fixed to :math:`h=1`.

    A lightweight, dependency-free alternative to :class:`TabulatedDESI` for
    one-off projects that need a different cosmology (e.g., a round
    :math:`\Omega_M=0.3`). :math:`E(z)` is evaluated analytically; comoving
    distance is pre-tabulated at construction time on the same redshift grid
    used to build :class:`TabulatedDESI`'s table, so
    :meth:`comoving_radial_distance` stays a fast interpolation rather than
    a per-call numerical integration.

    Parameters
    ----------
    omega_m : float, optional
        Matter density parameter. Default 0.3.

    Attributes
    ----------
    H0 : float
        Hubble constant in km/s/Mpc (fixed at 100, i.e., :math:`h=1`).
    h : float
        Dimensionless Hubble parameter (fixed at 1).
    hubble_time : float
        Hubble time in Gyr.

    Notes
    -----
    Redshift interpolation range for :meth:`comoving_radial_distance` is
    [0, 100]; :meth:`efunc` is evaluated analytically and is not restricted
    to that range.

    Examples
    --------
    >>> cosmo = FlatLambdaCDM(omega_m=0.3)
    >>> distance = cosmo.comoving_radial_distance([0.1, 0.2])
    >>> efunc = cosmo.efunc(0.3)

    """
    def __init__(self, omega_m=0.3):
        from scipy.integrate import cumulative_trapezoid

        self.omega_m = omega_m
        self.omega_l = 1. - omega_m

        self.H0 = 100.
        self.h = 1.
        self.hubble_time = 3.08567758e19 / 3.15576e16 / self.H0 # Hubble time [Gyr]

        self._z = np.hstack((0., np.logspace(-8, 2, 40001)))
        self._efunc = self._efunc_analytic(self._z)

        hubble_distance = C_LIGHT / self.H0 # Mpc/h (=Mpc, since h=1)
        self._comoving_radial_distance = hubble_distance * cumulative_trapezoid(
            1. / self._efunc, self._z, initial=0.)


    def __repr__(self):
        return f'FlatLambdaCDM(omega_m={self.omega_m}, h={self.h})'


    def _efunc_analytic(self, z):
        return np.sqrt(self.omega_m * (1. + z)**3 + self.omega_l)


    def efunc(self, z):
        r"""Return :math:`E(z) = H(z) / H_0`.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Dimensionless Hubble parameter at the given redshift(s).

        """
        return self._efunc_analytic(np.asarray(z))


    def comoving_radial_distance(self, z):
        r"""Return comoving radial distance.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Comoving radial distance in :math:`\mathrm{Mpc}/h`.

        """
        z = np.asarray(z)
        mask = (z < self._z[0]) | (z > self._z[-1])
        if mask.any():
            raise ValueError('Input z outside of tabulated range.')
        return np.interp(z, self._z, self._comoving_radial_distance, left=None, right=None)


    # public interface
    def luminosity_distance(self, z):
        r"""Return luminosity distance.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Luminosity distance in :math:`\mathrm{Mpc}/h`.

        """
        return self.comoving_radial_distance(z) * (1. + z)


    def distance_modulus(self, z):
        """Return the distance modulus.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Distance modulus in magnitudes (Hogg 1999, Eq. 24).

        """
        return 5. * np.log10(self.luminosity_distance(z)) + 25.


    def universe_age(self, z):
        """Return the age of the universe at the given redshift.

        Parameters
        ----------
        z : float or array-like
            Redshift.

        Returns
        -------
        float or :class:`numpy.ndarray`
            Age of the universe in Gyr.

        """
        from scipy.integrate import quad

        def _agefunc(z):
            return 1. / self.efunc(z) / (1. + z)


        if np.isscalar(z):
            integ, _ =  quad(_agefunc, z, np.inf)
            return integ * self.hubble_time
        else:
            age = []
            for _z in z:
                integ, _ =  quad(_agefunc, _z, np.inf)
                age.append(integ * self.hubble_time)
            return np.array(age)


# name of the default cosmology (TabulatedDESI) in the output header
DEFAULT_COSMOLOGY = 'DESI'

# names of alternate (non-default) cosmology models selectable from the
# command line; extend alongside build_cosmology() when adding a new model
COSMOLOGY_MODELS = ('flatLCDM',)


def cosmology_from_header(header):
    """Build the cosmology which was used to generate a catalog.

    Parameters
    ----------
    header : dict-like
        Primary header of the catalog. Catalogs generated before version 4.0.0
        do not have a ``COSMO`` keyword and are assumed to use the default.

    Returns
    -------
    Cosmology instance.

    """
    from types import SimpleNamespace

    name = header['COSMO'].strip() if 'COSMO' in header else DEFAULT_COSMOLOGY
    if name == DEFAULT_COSMOLOGY:
        return TabulatedDESI()
    return build_cosmology(name, SimpleNamespace(omega_m=header.get('OMEGAM')))


def build_cosmology(name, args):
    """Build an alternate cosmology model from parsed command-line arguments.

    Parameters
    ----------
    name : str or None
        Name of the cosmology model (one of :data:`COSMOLOGY_MODELS`), or
        ``None`` to keep the default DESI fiducial cosmology
        (:class:`TabulatedDESI`).
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; each model pulls whichever
        model-specific attribute(s) it needs (e.g. ``args.omega_m`` for
        ``flatLCDM``).

    Returns
    -------
    Cosmology instance, or ``None`` if ``name`` is ``None`` (callers should
    fall back to :class:`TabulatedDESI` in that case).

    """
    if name is None:
        return None

    if name == 'flatLCDM':
        return FlatLambdaCDM(omega_m=args.omega_m)

    errmsg = f'Unrecognized --cosmology {name!r}; choose from {COSMOLOGY_MODELS}.'
    log.critical(errmsg)
    raise ValueError(errmsg)

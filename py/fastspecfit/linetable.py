"""
fastspecfit.linetable
=====================

Table of all the known emission lines, read from a file.

"""
import os
from astropy.table import Table

from fastspecfit.logger import log

class LineTable(object):
    """Table of all the emission lines which can be fit.

    The lines which *are* fit are set by the constraints file; see
    :meth:`fastspecfit.emlines.EmlineConstraints.select_lines`.

    Parameters
    ----------
    emlines_file : str, optional
        Path to an ECSV emission-line parameter file. Defaults to the
        bundled ``data/emlines.ecsv``.

    Attributes
    ----------
    file : str
        Path to the emission-line file that was read.
    table : :class:`astropy.table.Table`
        Emission-line parameters.

    """
    COLUMNS = ('name', 'restwave', 'patch', 'isstrong', 'label', 'plotgroup')

    def __init__(self, emlines_file=None):
        if emlines_file is None:
            # use default emlines location
            from importlib import resources
            emlines_file = resources.files('fastspecfit').joinpath('data/emlines.ecsv')

        if not os.path.isfile(emlines_file):
            errmsg = f'Emission lines parameter file {emlines_file} does not exist.'
            log.critical(errmsg)
            raise FileNotFoundError(errmsg)

        self.file = emlines_file

        try:
            linetable = Table.read(emlines_file, format='ascii.ecsv', guess=False)
        except:
            errmsg = f'Problem reading emission lines parameter file {emlines_file}.'
            log.critical(errmsg)
            raise IOError(errmsg)

        missing = [col for col in self.COLUMNS if col not in linetable.colnames]
        if missing:
            errmsg = (f'Emission lines parameter file {emlines_file} is missing the column(s) '
                      f'{", ".join(missing)}; files from before version 4.0.0 need to be updated.')
            log.critical(errmsg)
            raise ValueError(errmsg)

        linetable.sort('restwave', kind='stable') # narrow lines before broad ones

        self.table = linetable

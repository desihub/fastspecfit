"""
fastspecfit.test.test_linetable
===============================

"""
import os
import pytest


def test_linetable():
    import astropy
    from fastspecfit.linetable import LineTable
    emline_table = LineTable(emlines_file=None)
    assert(os.path.isfile(emline_table.file))
    assert(type(emline_table.table) == astropy.table.Table)

    with pytest.raises(FileNotFoundError):
        LineTable(emlines_file='doesnotexist.ecsv')


def test_missing_columns(tmp_path):
    """Files from before version 4.0.0 do not have all the columns."""
    from fastspecfit.linetable import LineTable
    old = str(tmp_path / 'old.ecsv')
    table = LineTable().table
    table.remove_column('label')
    table.write(old, format='ascii.ecsv')
    with pytest.raises(ValueError, match='label'):
        LineTable(emlines_file=old)

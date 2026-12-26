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


def test_broad_components():
    """The broad components differ from the narrow lines only by their names."""
    from fastspecfit.linetable import LineTable
    table = LineTable().table
    rows = {row['name']: row for row in table}
    assert len(rows) == len(table) # unique names
    broad = [name for name in rows if name.endswith('_broad')]
    assert 'halpha_broad' in broad
    for name in broad:
        for col in table.colnames:
            if col != 'name':
                assert rows[name][col] == rows[name.removesuffix('_broad')][col], (name, col)


def test_missing_columns(tmp_path):
    """Files from before version 4.0.0 do not have all the columns."""
    from fastspecfit.linetable import LineTable
    old = str(tmp_path / 'old.ecsv')
    table = LineTable().table
    table.remove_column('label')
    table.write(old, format='ascii.ecsv')
    with pytest.raises(ValueError, match='label'):
        LineTable(emlines_file=old)

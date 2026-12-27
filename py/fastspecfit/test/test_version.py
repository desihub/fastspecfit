"""
fastspecfit.test.test_version
=============================

"""
import re
import pytest
from fastspecfit import __version__ as theVersion


def test_version():
    """Ensure the version conforms to PEP386/PEP440.

    """
    assert(re.search(r'([0-9]+!)?([0-9]+)(\.[0-9]+)*((a|b|rc|\.post|\.dev)[0-9]+)?', theVersion))


def test_version_option(capsys):
    """--version works without the required arguments."""
    from fastspecfit.fastspecfit import parse
    from fastspecfit.qa import parse as parse_qa

    for parser in (parse, parse_qa):
        with pytest.raises(SystemExit) as err:
            parser(['--version'])
        assert err.value.code == 0
        assert capsys.readouterr().out == f'fastspecfit {theVersion}\n'

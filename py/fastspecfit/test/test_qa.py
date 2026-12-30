"""
fastspecfit.test.test_qa
========================

Tests for the layout of the QA figures; the figures themselves are made in
``test_fastspecfit.py``.

"""
import pytest


def test_wrap_title():
    from fastspecfit.qa import _wrap_title

    assert _wrap_title(r'H$\alpha$+[NII]') == r'H$\alpha$+[NII]'
    title = 'A' * 15 + '+' + 'B' * 15 + '+C'
    assert _wrap_title(title) == 'A' * 15 + '+\n' + 'B' * 15 + '+C'
    assert _wrap_title('A' * 40) == 'A' * 40 # cannot be split


@pytest.mark.parametrize('constraints_file', ['emline-constraints.yaml', 'emline-constraints-hii.yaml', 'emline-constraints-qso.yaml'])
@pytest.mark.parametrize('fitstack', [False, True])
def test_line_panels_fit(constraints_file, fitstack):
    """There is room for a panel for every group of lines."""
    import matplotlib.pyplot as plt
    from importlib import resources
    from fastspecfit.emlines import EmlineConstraints
    from fastspecfit.linetable import LineTable
    from fastspecfit.qa import _setup_figure

    constraints = EmlineConstraints(str(resources.files('fastspecfit').joinpath('data', constraints_file)))
    nline = len(set(constraints.select_lines(LineTable().table)['plotgroup']))

    default, wide = [_setup_figure(False, fitstack, None, nline=n) for n in (0, nline)]
    fig, gs, _, _, _, nlinecols = wide
    nrows = gs.nrows - (0 if fitstack else 4) # rows above the line panels
    assert nrows * nlinecols >= nline
    assert default[1].nrows - (0 if fitstack else 4) == 6
    assert fig.get_figheight() >= default[0].get_figheight()
    plt.close(fig)
    plt.close(default[0])

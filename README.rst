.. image:: https://github.com/desihub/fastspecfit/raw/main/doc/_static/fastspecfit-logo.png
   :height: 180px
   :target: https://github.com/desihub/fastspecfit/raw/main/doc/_static/fastspecfit-logo.png
   :alt: FastSpecFit logo

|Actions Status| |Coveralls Status| |Documentation Status| |PyPI Version| |arXiv Reference| |ASCL Reference|

.. |Actions Status| image:: https://github.com/desihub/fastspecfit/actions/workflows/python-package.yml/badge.svg?branch=main
    :target: https://github.com/desihub/fastspecfit/actions/workflows/python-package.yml?query=branch%3Amain
    :alt: GitHub Actions CI Status

.. |Coveralls Status| image:: https://coveralls.io/repos/desihub/fastspecfit/badge.svg?branch=main
    :target: https://coveralls.io/github/desihub/fastspecfit?branch=main
    :alt: Test Coverage Status

.. |Documentation Status| image:: https://app.readthedocs.org/projects/fastspecfit/badge/?version=latest
    :target: https://fastspecfit.readthedocs.io/en/latest/
    :alt: Documentation Status

.. |PyPI Version| image:: https://img.shields.io/pypi/v/fastspecfit
    :target: https://pypi.org/project/fastspecfit
    :alt: PyPI Version

.. |arXiv Reference| image:: https://img.shields.io/badge/arXiv-2611.22914-b31b1b.svg
    :target: https://arxiv.org/abs/2611.22914
    :alt: arXiv Reference

.. |ASCL Reference| image:: https://img.shields.io/badge/ascl-2308.005-blue.svg?colorB=262255
    :target: https://ascl.net/2308.005
    :alt: ASCL Reference

``FastSpecFit`` is a fast stellar continuum and emission-line modeling code for
`DESI`_ galaxies and quasars. It uses physically motivated stellar population
synthesis and emission-line templates to jointly model UV/optical
spectrophotometry and ultraviolet through infrared broadband photometry
(``fastspec``), or just the broadband photometry (``fastphot``).

Getting Started
---------------

Install the latest release from `PyPI`_ with::

  python -m pip install fastspecfit

``FastSpecFit`` also needs several external data files, including the stellar
population synthesis templates and dust maps, which are described in the
`installation instructions`_. After that, fitting the spectra in a Redrock
catalog is a single command::

  fastspec redrock-main-dark-10000.fits -o fastspec.fits

The `documentation`_ includes tutorials, a description of the algorithms and the
data model, and instructions for working with the public `value-added
catalogs`_. Please report problems or ask questions by opening an `issue`_.

Citing FastSpecFit
------------------

If you use ``FastSpecFit`` or any of its value-added catalogs in your research,
please cite `Moustakas et al. (2026)`_, which has been submitted to *The
Astrophysical Journal*. If you use the code itself, please also cite the `ASCL
software record`_. The BibTeX entries and the acknowledgment text which is
required when using DESI data are on the `acknowledgments page`_.

Use of Generative AI
--------------------

``FastSpecFit`` has been in development since late-2020, and we only
began using generative AI tools in May 2026, after the release of
version 3.2.1. Since then, we have used Claude Code (Claude Sonnet
4.6, Opus 5.5, and Opus 5.6; Anthropic) to assist with writing and
refactoring code, tests, and documentation, and with deriving parts of
the models described in the technical notes (particularly centered
around optimization and speed). The authors make the scientific and
design decisions, review and test the AI-assisted changes, and take
full responsibility for the code and its results.

Acknowledgments
---------------

``FastSpecFit`` is developed by John Moustakas (Siena University) with
important contributions from many `colleagues`_. John Moustakas gratefully
acknowledges funding support for this work from the U.S. Department of Energy,
Office of Science, Office of High Energy Physics under Award Number
DE-SC0020086.

License and Versioning
----------------------

``FastSpecFit`` is distributed under a `BSD 3-Clause license`_. The data model
can change between minor releases; see our `versioning policy`_.

.. _`DESI`: https://desi.lbl.gov
.. _`PyPI`: https://pypi.org/project/fastspecfit
.. _`documentation`: https://fastspecfit.readthedocs.io/en/latest/
.. _`installation instructions`: https://fastspecfit.readthedocs.io/en/latest/install.html
.. _`value-added catalogs`: https://fastspecfit.readthedocs.io/en/latest/vacs.html
.. _`issue`: https://github.com/desihub/fastspecfit/issues
.. _`Moustakas et al. (2026)`: https://scixplorer.org/abs/2026arXiv261122914M/abstract
.. _`ASCL software record`: https://ui.adsabs.harvard.edu/abs/2023ascl.soft08005M/abstract
.. _`acknowledgments page`: https://fastspecfit.readthedocs.io/en/latest/acknowledgments.html
.. _`colleagues`: https://github.com/desihub/fastspecfit/blob/main/AUTHORS.rst
.. _`BSD 3-Clause license`: https://github.com/desihub/fastspecfit/blob/main/LICENSE.rst
.. _`versioning policy`: https://fastspecfit.readthedocs.io/en/latest/changes.html#versioning-policy

# Contributing to FastSpecFit

Contributions of all kinds are welcome, including bug reports, questions, and
improvements to the code or documentation.

## Reporting a problem

Please open an [issue](https://github.com/desihub/fastspecfit/issues) with the
command you ran, the full error message, and the version of `FastSpecFit` you
are using. If the problem is with a particular object, please include its
`TARGETID` and the name of the data release or production.

## Contributing code

For anything larger than a small fix, please open an issue first so we can
discuss the approach. Then create a branch (or fork the repository), install the
code with its test dependencies, and run the tests.

```bash
python -m pip install -e ".[test]"
pytest
```

The tests download a template file (~100 MB) unless there is already a copy in
`$FTEMPLATES_DIR`.

In your pull request, please describe what changed and why, add a test where
possible, and add one line to the
[change log](https://github.com/desihub/fastspecfit/blob/main/doc/changes.rst).

## Use of generative AI

AI-assisted contributions are welcome, but the pull request should
state which tools you used and what you used them for. You are
responsible for reviewing, testing, and understanding everything you
submit.

***************
Getting Started
***************

Requirements
============

EDIBLES needs Python 3.9 or later (we use 3.11) and the following packages, which
``pip`` installs automatically:

* `NumPy <https://numpy.org/>`_
* `SciPy <https://scipy.org/>`_
* `Astropy <https://www.astropy.org>`_
* `Matplotlib <https://matplotlib.org/>`_
* `Pandas <https://pandas.pydata.org/>`_
* `lmfit <https://pypi.org/project/lmfit/>`_
* `specutils <https://pypi.org/project/specutils/>`_
* `PyQt5 <https://pypi.org/project/PyQt5/>`_ (only for the GUI tools)

To build this documentation you also need ``sphinx``, ``sphinx-rtd-theme`` and
``sphinx-automodapi`` (see ``docs/requirements.txt``).

Installation
============

We recommend a separate environment, for example with conda::

    conda create -n edibles python=3.11
    conda activate edibles

Then clone the repository and install the package. If you only want to use the
code::

    git clone https://github.com/jancami/edibles.git
    cd edibles
    pip install .

If you plan to change the code, install it in developer ("editable") mode, so that
your changes take effect without reinstalling::

    pip install -e .

The `examples <https://github.com/jancami/edibles/blob/master/examples/>`_ folder
contains basic and advanced usage examples.

Getting the data
================

The EDIBLES spectra are not part of the package. Members of the EDIBLES team can get
the current data release (DR5) from the shared Dropbox folder
``EDIBLES/DATA_RELEASES/DR5``; see :doc:`datarelease` for its contents. The raw data
of ESO programme 194.C-0833 are public in the
`ESO Science Archive <https://archive.eso.org>`_.

Environment variables
=====================

Two environment variables tell the package where the data are and which data release
they are. Set both.

``EDIBLES_DATADIR``
    The root folder of the data release, i.e. the folder that contains
    ``combined/``, ``orders/`` and ``tell_corr/`` for DR5. File names returned by the
    oracle are relative to this folder.

``EDIBLES_DATARELEASE``
    ``DR5`` (the default) or an older release (``DR4``, ``DR3``). DR5 and DR4 files
    have a different format; the code reads both.

``EDIBLES_PYTHONDIR`` (optional)
    The folder that contains the ``edibles`` package. Only needed in special set-ups;
    by default the installed package is used.

bash or zsh (``~/.bashrc`` or ``~/.zshrc``)::

    export EDIBLES_DATADIR=~/Dropbox/EDIBLES/DATA_RELEASES/DR5/
    export EDIBLES_DATARELEASE=DR5

csh or tcsh (``~/.cshrc``)::

    setenv EDIBLES_DATADIR ~/Dropbox/EDIBLES/DATA_RELEASES/DR5/
    setenv EDIBLES_DATARELEASE DR5

Windows: open "Control Panel > System and Security > System > Advanced system
settings > Environment Variables", choose "New" and add both variables (for example
``EDIBLES_DATADIR`` = ``C:\Users\<you>\Dropbox\EDIBLES\DATA_RELEASES\DR5\``).

Open a new terminal afterwards, and check with::

    python -c "import edibles; print(edibles.DATADIR, edibles.DATARELEASE)"

You are now ready for some science: see :doc:`spectra`.

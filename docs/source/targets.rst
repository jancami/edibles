*************************************
Targets, sightlines and observations
*************************************

The folder ``edibles/data/targets`` holds everything we know about the 124 EDIBLES
targets, in four plain CSV files:

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - File
     - One row per
     - Contents
   * - ``targets.csv``
     - target
     - HD name, other names, RA/Dec, V, Gaia DR3 id (from SIMBAD)
   * - ``parameters.csv``
     - target × parameter × source
     - spectral type, E(B−V), N(H I), N(H2), f(H2), R(V), Jenkins' F*: every
       literature value with its reference, one flagged as preferred
   * - ``references.csv``
     - reference
     - ADS bibcode and short description
   * - ``observations.csv``
     - observation
     - all 525 executions of 194.C-0833 in the ESO archive, with sub-run, setting,
       DR5 status and notes

Several values of the same quantity can coexist in ``parameters.csv``; the column
``preferred`` marks the one we adopt (used in the DR5 paper). Reading the preferred
values with pandas::

    import pandas as pd
    from edibles import EDIBLES_PYTHONDIR

    p = pd.read_csv(EDIBLES_PYTHONDIR / "data" / "targets" / "parameters.csv")
    best = p[p.preferred == 1].pivot(index="target", columns="parameter", values="value")
    print(best.loc["HD170740"])

Target names in these files are HD numbers without spaces (``HD170740``).

The rules for choosing preferred values, the sources used, how the files are rebuilt,
and the known open issues are in the
`README of the targets folder
<https://github.com/jancami/edibles/blob/master/edibles/data/targets/README.md>`_.

.. note::
   The oracle (see :doc:`spectra`) still reads the older files in
   ``edibles/data/sightline_data``; it should eventually use ``edibles/data/targets``.

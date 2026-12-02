******************
Loading a spectrum
******************

Two classes do most of the work:

* :class:`~edibles.utils.edibles_oracle.EdiblesOracle` finds observations: by target,
  wavelength, and sightline properties such as E(B−V).
* :class:`~edibles.utils.edibles_spectrum.EdiblesSpectrum` reads one spectrum file.

Both need the environment variables described in :doc:`install`.

Reading a file directly
=======================

File names are relative to ``EDIBLES_DATADIR`` (see :doc:`datarelease`)::

    import matplotlib.pyplot as plt
    from edibles.utils.edibles_spectrum import EdiblesSpectrum

    sp = EdiblesSpectrum("combined/HD170740_2014-09-16T01:56:59_564nm_redu.fits")
    print(sp.target, sp.date, sp.v_bary)

    sp.getSpectrum(xmin=5770, xmax=5810)       # select a wavelength range (Å)
    plt.plot(sp.bary_wave, sp.bary_flux)       # barycentric wavelengths
    plt.xlabel("Wavelength (Å)")
    plt.show()

After ``getSpectrum``, ``sp.wave``/``sp.flux`` hold the selected range in the observed
frame and ``sp.bary_wave``/``sp.bary_flux`` in the barycentric frame. The full spectrum
stays available as ``sp.raw_wave``, ``sp.raw_flux`` and ``sp.raw_bary_wave``.

.. note::
   ``getSpectrum`` stops with an error if ``xmin`` or ``xmax`` lies outside the
   spectrum. Check ``sp.raw_wave.min()`` and ``sp.raw_wave.max()``, and pick the
   right arm: for example, the 5780 Å DIB is in ``564nm_redu``, not ``564nm_redl``.

Finding observations with the oracle
====================================

The oracle searches the observation log of the data release::

    from edibles.utils.edibles_oracle import EdiblesOracle

    oracle = EdiblesOracle()
    files = oracle.getFilteredObsList(object=["HD 170740"], Wave=5797)
    for f in files:
        print(f)

    sp = EdiblesSpectrum(files.iloc[0])

``object`` takes a list of names written as in the obs log (``"HD 170740"``, with a
space). Further keywords filter on sightline properties, for example
``EBV_min=0.3``; see
:meth:`~edibles.utils.edibles_oracle.EdiblesOracle.getFilteredObsList`.

.. note::
   For DR5 the obs log (``edibles/data/DR5_ObsLog.csv``) lists only the single-order
   files in ``orders/``, so ``MergedOnly=True`` returns nothing yet. To use a
   ``combined`` spectrum, open it by name as above.

Target and sightline information (spectral types, E(B−V), N(H), R(V), ...) is described
in :doc:`targets`.

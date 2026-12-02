*****************
Data release DR5
*****************

DR5 is the final EDIBLES data release: a complete re-reduction of all UVES spectra of
ESO Large Programme 194.C-0833 by Alexander Ebenbichler (2026). The reduction uses the
ESO pipeline (EDPS/esorex) with superflats, made by co-adding at least 100 flats per
setting within periods of stable instrument configuration, and the "average"
extraction method. The reduction code is at
https://github.com/alex-ebi/EDIBLES-DR5. Details will be in the DR5 paper
(EDIBLES XI).

Settings
========

Every observation exposes the blue and the red arm of UVES at the same time, in one of
two dichroic settings. The red arm has two CCDs (``redl``, ``redu``), so there are six
"arms" in total:

=========  =====  ================================
Setting    Arm    File label
=========  =====  ================================
DIC1       blue   ``346nm_blue``
DIC1       red    ``564nm_redl``, ``564nm_redu``
DIC2       blue   ``437nm_blue``
DIC2       red    ``860nm_redl``, ``860nm_redu``
=========  =====  ================================

Folder layout
=============

The release folder (``EDIBLES_DATADIR``) contains three flat folders:

==============  ======  ==========================================================
Folder          Files   Contents
==============  ======  ==========================================================
``combined``    1,556   one merged spectrum per observation and arm
``orders``      35,633  the same data, one file per echelle order
``tell_corr``   11,902  telluric-corrected red orders (subset of orders, see below)
==============  ======  ==========================================================

File names are::

    <TARGET>_<TEMPLATE START>_<SETTING>nm_<ARM>[_O<ORDER>].fits

for example ``combined/HD170740_2014-09-16T01:56:59_564nm_redu.fits`` or
``orders/HD170740_2014-09-16T01:56:59_564nm_redu_O9.fits``. ``TARGET`` is the HD
number without spaces; ``TEMPLATE START`` is the UT start of the observing template
(the ``TPL.START`` keyword), which identifies the observation.

File format
===========

``combined`` and ``orders`` files have the original ESO header in the primary HDU
and a binary table (extension 1, ``SCI``) with the columns

``WAVE``, ``FLUX``, ``FLUX_ERROR``
    Wavelength (Å), flux and its uncertainty. The wavelengths are not corrected to
    the barycentre; :class:`~edibles.utils.edibles_spectrum.EdiblesSpectrum` applies
    the barycentric correction from the header (``bary_wave``).
``FLAT``
    Flat-field values along the spectrum (exact meaning to be confirmed).
``ORDER``
    Echelle order of each pixel.
``M_WAVE``, ``CFLUX``, ``MTRANS`` (red arms only)
    Telluric model wavelength, telluric-corrected flux and model transmission.

``tell_corr`` files are molecfit-style tables (columns ``chip, lambda, flux, weight,
mlambda, mtrans, mweight, cflux, qual``) for the red orders 564L O11–22, 564U O1–16,
860L O3–20 and 860U O3–12.

.. note::
   Still to be confirmed with the reduction team: the exact wavelength frame of
   ``WAVE`` and the meaning of ``FLAT``, and how the telluric columns in
   ``combined``/``orders`` relate to ``tell_corr``.

Completeness
============

The ESO archive holds 525 template executions (454 OBs) of 194.C-0833 for 124 targets
(see :doc:`targets`). The DR5 delivery of November 2026 contains all of them except:

* λ Sco (HD 158926) and κ Ori (HD 38771), bright stars that were in DR4: still to be
  reduced for DR5;
* the 437 nm arm of HD 135591 on 2015-07-01.

Earlier releases
================

DR3 and DR4 used one folder per target (``HD######/BLUE_346`` ...) with
1D FITS spectra (flux in the primary HDU, wavelength from ``CRVAL1``/``CDELT1``). Set
``EDIBLES_DATARELEASE`` to ``DR4`` or ``DR3`` to read them.

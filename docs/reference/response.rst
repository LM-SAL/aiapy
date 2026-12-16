=============================
Response (``aiapy.response``)
=============================

.. _channel-migration:

Moving from the ``Channel`` of aiapy 0.12
=========================================

.. warning::

    Calls such as ``channel.wavelength_response()`` still run, but the result now includes the pixel solid angle.
    This changes both the values and the units, from ``cm2 DN / ph`` to ``cm2 DN sr / (ph pix)``.
    Divide by ``channel.pixel_solid_angle`` to recover the previous units.

Pass calibration and crosstalk options to `~aiapy.response.Channel`.
For example, the following calls give the same response in ``cm2 DN / ph`` at time ``t``.

.. code-block:: python

    # aiapy 0.12
    channel = Channel(94 * u.angstrom)
    response = channel.wavelength_response(obstime=t, include_eve_correction=True, correction_table=table)

    # Now
    channel = Channel(94 * u.angstrom, include_eve_correction=True, correction_table=table)
    response = channel.wavelength_response(obstime=t) / channel.pixel_solid_angle

With ``include_eve_correction=True`` and no observation time, the first calibration epoch now sets the EVE correction.
This raises ``ValueError`` if the table lacks a calibration for the channel, as SolarSoft's tables do for 4500 Å.

In both columns below, ``channel = Channel(94 * u.angstrom)``.

.. list-table::
    :header-rows: 1
    :widths: 50 50

    * - aiapy 0.12
      - Now
    * - ``channel.wavelength_response()``, in ``cm2 DN / ph``
      - ``channel.wavelength_response() / channel.pixel_solid_angle``
    * - ``channel.eve_correction(t, correction_table=table)``
      - ``Channel(94 * u.angstrom, correction_table=table).eve_correction(t)``
    * - ``channel.effective_area``, which left out the crosstalk
      - ``Channel(94 * u.angstrom, include_crosstalk=False).effective_area()``
    * - ``channel.crosstalk``
      - ``channel.effective_area() - Channel(94 * u.angstrom, include_crosstalk=False).effective_area()``
    * - ``channel.contamination``
      - Included in ``channel.effective_area()``
    * - ``channel.plate_scale``
      - ``channel.pixel_solid_angle``
    * - ``channel.primary_reflectance``, ``channel.secondary_reflectance``
      - ``channel.primary_mirror_reflectance``, ``channel.secondary_mirror_reflectance``
    * - ``channel.entrance_filter_efficiency``, ``channel.focal_plane_filter_efficiency``
      - ``channel.entrance_filter_transmittance``, ``channel.focal_plane_filter_transmittance``
    * - ``channel.geometrical_collecting_area``
      - ``channel.geometrical_area``
    * - ``channel.quantum_efficiency``
      - ``channel.effective_quantum_efficiency``

Reference
=========

.. automodapi:: aiapy.response
    :no-inheritance-diagram:
    :no-heading:

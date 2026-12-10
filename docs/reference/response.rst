=============================
Response (``aiapy.response``)
=============================

Moving from the ``Channel`` of aiapy 0.12
=========================================

`~aiapy.response.Channel` takes its options when it is made, and its methods take only the time of the observation.
With ``channel = Channel(94 * u.angstrom)`` in both columns, calls written for aiapy 0.12 become:

.. list-table::
    :header-rows: 1
    :widths: 50 50

    * - aiapy 0.12
      - Now
    * - ``channel.wavelength_response(obstime=t, include_eve_correction=True, correction_table=table)``
      - ``Channel(94 * u.angstrom, include_eve_correction=True, correction_table=table).wavelength_response(obstime=t)``
    * - ``channel.wavelength_response()``, in ``cm2 DN / ph``
      - ``channel.wavelength_response() / channel.pixel_solid_angle``
    * - ``channel.eve_correction(t, correction_table=table)``
      - ``Channel(94 * u.angstrom, correction_table=table).eve_correction(t)``
    * - ``channel.effective_area``, which left out the crosstalk
      - ``Channel(94 * u.angstrom, include_crosstalk=False).effective_area()``
    * - ``channel.crosstalk``
      - ``channel.effective_area() - Channel(94 * u.angstrom, include_crosstalk=False).effective_area()``
    * - ``channel.gain``
      - ``channel.energy_per_photon / channel.energy_per_electron * channel.camera_gain``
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

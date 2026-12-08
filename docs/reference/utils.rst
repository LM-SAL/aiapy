===========================
Utilities (``aiapy.utils``)
===========================

.. Written by hand, as automodapi shows the docstring of the Quantity class for a Quantity constant.

.. py:data:: aiapy.utils.EUV_CHANNELS
    :type: astropy.units.Quantity
    :value: [94, 131, 171, 193, 211, 304, 335] Å

    Wavelengths of the seven extreme-ultraviolet channels :cite:p:`lemen2012`.
    The array is read-only.

.. py:data:: aiapy.utils.FUV_CHANNELS
    :type: astropy.units.Quantity
    :value: [1600, 1700, 4500] Å

    Wavelengths of the two ultraviolet channels (1600 and 1700 Å) and the visible-light channel (4500 Å) :cite:p:`lemen2012`.
    The array is read-only.

.. automodapi:: aiapy.utils
    :skip: AIApyWarning, AIApyUserWarning
    :no-inheritance-diagram:

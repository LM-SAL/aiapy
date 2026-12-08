"""
The lists of AIA channels and a decorator for validating arguments that take
one.
"""

import inspect
import functools

import astropy.units as u

__all__ = ["EUV_CHANNELS", "FUV_CHANNELS", "validate_channel"]

# The channels are those of the instrument paper, Lemen et al. (2012).
# The seven extreme-ultraviolet channels
EUV_CHANNELS = [94, 131, 171, 193, 211, 304, 335] * u.angstrom
# The two ultraviolet channels (1600 and 1700 Å) and the visible-light channel (4500 Å)
FUV_CHANNELS = [1600, 1700, 4500] * u.angstrom
# An edit in place would change what the functions that read these take as a channel
EUV_CHANNELS.flags.writeable = False
FUV_CHANNELS.flags.writeable = False
_all_channels = [*EUV_CHANNELS, *FUV_CHANNELS]


def validate_channel(argument, *, valid_channels="all"):
    """
    Parameters
    ----------
    argument : str
        Argument name to validate.
    valid_channels : list or str, optional
        List of valid channels.
        Defaults to "all", which will validate against the list of all AIA channels.
    """
    if valid_channels == "all":
        valid_channels = _all_channels

    def outer(function):
        sig = inspect.signature(function)
        if argument not in sig.parameters:
            msg = f"Did not find {argument} in function signature ({sig})."
            raise ValueError(msg)

        @functools.wraps(function)
        def inner(*args, **kwargs):
            all_args = sig.bind(*args, **kwargs)
            channel = all_args.arguments[argument]
            try:
                match = [c for c in valid_channels if u.isclose(channel, c)] if isinstance(channel, u.Quantity) else []
            except u.UnitsError:
                match = []
            if not match:
                msg = f'channel "{channel}" not in list of valid channels: {valid_channels}.'
                raise ValueError(msg)
            # Pass the valid channel on, as functions look it up in tables keyed by its exact value in Angstrom
            all_args.arguments[argument] = match[0]
            return function(*all_args.args, **all_args.kwargs)

        return inner

    return outer

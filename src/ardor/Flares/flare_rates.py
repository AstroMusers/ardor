"""Adopted flare-injection probabilities."""


def spi_flaring_probability_per_two_minute_cadence(sp_type):
    """Return the adopted SPI probability per cadence, or None for an unknown type."""
    if sp_type == 'M':
        return 1.4e-4
    if sp_type == 'F':
        return 1e-4
    if sp_type == 'G' or sp_type == 'K':
        return 5e-5
    return None


def nonflaring_probability_per_two_minute_cadence():
    """Return the legacy non-flaring probability per two-minute cadence."""
    return 2.78e-8
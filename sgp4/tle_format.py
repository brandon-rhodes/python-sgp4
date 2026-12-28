"""Routines that support the old TLE format.

These routines used to live in the `io` module, but that forced innocent
users who merely wanted to validate TLE lines to also import the entire
Python version of `twoline2rv()`, which most users hopefully are getting
from the C++ extension instead.

"""
def validate_tle(line1, line2):
    """Raise an exception if two lines don't look like a valid TLE."""
    verify_checksum(line1, line2)
    _check_line_1(line1)
    _check_line_2(line2)
    satnum1 = line1[2:7]
    satnum2 = line2[2:7]
    if satnum1 != satnum2:
        raise ValueError(f'satnum on line 1 {satnum1!r} != line 2 {satnum2!r}')

def fix_checksum(line):
    """Return a new copy of the TLE `line` with the correct checksum appended.

    This discards any existing checksum character.

    """
    return line[:68].ljust(68) + str(compute_checksum(line))

def compute_checksum(line):
    """Compute the TLE checksum for the given `line`."""
    return sum((int(c) if c.isdigit() else c == '-') for c in line[0:68]) % 10

def verify_checksum(*lines):
    """Verify the checksum of one or more TLE lines.

    Raises `ValueError` if any of the lines fails its checksum, and
    includes the failing line in the error message.

    """
    for line in lines:
        checksum = line[68:69]
        if not checksum.isdigit():
            continue
        checksum = int(checksum)
        computed = compute_checksum(line)
        if checksum != computed:
            complaint = ('TLE line gives its checksum as {}'
                         ' but in fact tallies to {}:\n{}')
            raise ValueError(complaint.format(checksum, computed, line))

LINE1 = '1 NNNNNC NNNNNAAA NNNNN.NNNNNNNN +.NNNNNNNN +NNNNN-N +NNNNN-N N NNNNN'
LINE2 = '2 NNNNN NNN.NNNN NNN.NNNN NNNNNNN NNN.NNNN NNN.NNNN NN.NNNNNNNNNNNNNN'

error_message = """TLE format error

The Two-Line Element (TLE) format was designed for punch cards, and so
is very strict about the position of every period, space, and digit.
Your line does not quite match.  Here is the official format for line {0}
with an N where each digit should go, followed by the line you provided:

{1}
{2}"""

def _check_line_1(line):
    good = (
        len(line) >= 64 and
        line.startswith('1 ') and
        line[8] == ' ' and
        line[23] == '.' and
        line[32] == ' ' and
        line[34] == '.' and
        line[43] == ' ' and
        line[52] == ' ' and
        line[61] == ' ' and
        line[63] == ' '
    )
    if not good:
        raise ValueError(error_message.format(1, LINE1, line))

def _check_line_2(line):
    good = (
        len(line) >= 68 and
        line.startswith('2 ') and
        line[7] == ' ' and
        line[11] == '.' and
        line[16] == ' ' and
        line[20] == '.' and
        line[25] == ' ' and
        line[33] == ' ' and
        line[37] == '.' and
        line[42] == ' ' and
        line[46] == '.' and
        line[51] == ' '
    )
    if not good:
        raise ValueError(error_message.format(2, LINE2, line))

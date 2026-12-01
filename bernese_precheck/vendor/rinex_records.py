"""RINEX 3 record framing from ObsPrecision/clear_rinex_lli.py."""

import re

LAYOUT_MARKER = b'MYTOOLS OBS FIELD=15; VALUE=14; SSI=1; NO LLI'
OBSERVATION_SUFFIX = re.compile(r'\.(?:[0-9]{2}o|rnx|obs)$', re.I)


def observation_types(header):
    types, expected, current = {}, {}, None
    for line in header:
        if line[60:80].strip() != b'SYS / # / OBS TYPES':
            continue
        if line[:1] != b' ':
            current = line[:1].decode('ascii')
            expected[current] = int(line[3:6])
            types[current] = []
        if current is None:
            raise ValueError('Observation-type continuation without a system')
        types[current].extend(line[7:60].decode('ascii').split())
    if not types or any(len(types[system]) != count for system, count in expected.items()):
        raise ValueError('Incomplete SYS / # / OBS TYPES header')
    return types


def read_header(stream):
    header = []
    for line in stream:
        header.append(line)
        if line[60:80].strip() == b'END OF HEADER':
            break
    if not header or header[-1][60:80].strip() != b'END OF HEADER':
        raise ValueError('Missing END OF HEADER')
    if not 3 <= float(header[0][:9]) < 4 or header[0][20:21] != b'O':
        raise ValueError('Expected a RINEX 3 observation file')
    compact = any(line[:60].strip() == LAYOUT_MARKER and
                  line[60:80].strip() == b'COMMENT' for line in header)
    return header, observation_types(header), 15 if compact else 16


def data_lines(stream, types, width):
    """Yield (bytes, epoch or None, satellite or None, [(type, offset)]).

    Preserve event payload and apply in-file observation-type updates.
    """
    active, offset, sat, epoch = None, 0, None, None
    types = types.copy()
    special_lines, observation_epoch = 0, False
    header_update = None
    for line in stream:
        if special_lines:
            special_lines -= 1
            if header_update is not None:
                header_update.append(line)
                if not special_lines:
                    if any(record[60:80].strip() == b'SYS / # / OBS TYPES' for record in header_update):
                        types.update(observation_types(header_update))
                    header_update = None
            yield line, None, None, []
            continue
        if line.startswith(b'>'):
            flag, count = int(line[31:32]), int(line[32:35])
            observation_epoch = flag in (0, 1, 6)
            special_lines = 0 if observation_epoch else count
            header_update = [] if flag == 4 and count else None
            parts = line[1:31].split()
            epoch = tuple(map(int, parts[:5])) + (float(parts[5]),) if flag in (0, 1) else None
            active, offset, sat = None, 0, None
            yield line, epoch, None, []
            continue
        if not observation_epoch:
            yield line, None, None, []
            continue
        if re.fullmatch(rb'[A-Z][0-9]{2}', line[:3]):
            sat = line[:3].decode('ascii')
            if sat[0] not in types:
                raise ValueError(f'No observation types for {sat[0]}')
            active, offset = types[sat[0]], 0
        elif not (line.startswith(b'   ') and active is not None):
            if not line.strip():
                yield line, None, None, []
                continue
            raise ValueError(f'Unexpected observation line: {line[:30]!r}')
        body = line.rstrip(b'\r\n')
        available = max(0, (len(body)-3+width-1)//width)
        fields_here = min(available, len(active)-offset)
        fields = [(active[offset+i], 3+width*i) for i in range(fields_here)]
        yield line, epoch, sat, fields
        offset += fields_here
        if offset >= len(active):
            active = None
    if special_lines:
        raise ValueError('Incomplete event payload')

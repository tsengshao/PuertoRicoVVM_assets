"""Decode the NOAA GRIB2 records with the cluster's ecCodes C library."""
from ctypes import CDLL, POINTER, byref, c_char_p, c_double, c_int, c_long, c_size_t, c_void_p, create_string_buffer

import numpy as np

from .tiling import Grid


class Decoder:
    def __init__(self, library):
        self.lib = CDLL(library)
        self.lib.codes_handle_new_from_message_copy.argtypes = [c_void_p, c_char_p, c_size_t]
        self.lib.codes_handle_new_from_message_copy.restype = c_void_p
        self.lib.codes_handle_delete.argtypes = [c_void_p]
        self.lib.codes_get_long.argtypes = [c_void_p, c_char_p, POINTER(c_long)]
        self.lib.codes_get_double.argtypes = [c_void_p, c_char_p, POINTER(c_double)]
        self.lib.codes_get_string.argtypes = [c_void_p, c_char_p, c_char_p, POINTER(c_size_t)]
        self.lib.codes_get_double_array.argtypes = [c_void_p, c_char_p, POINTER(c_double), POINTER(c_size_t)]
        self.lib.codes_get_error_message.argtypes = [c_int]
        self.lib.codes_get_error_message.restype = c_char_p

    def check(self, status):
        if status:
            raise ValueError(self.lib.codes_get_error_message(status).decode())

    def number(self, handle, key, floating=False):
        value = c_double() if floating else c_long()
        getter = self.lib.codes_get_double if floating else self.lib.codes_get_long
        self.check(getter(handle, key.encode(), byref(value)))
        return value.value

    def text(self, handle, key):
        buffer = create_string_buffer(80)
        length = c_size_t(len(buffer))
        self.check(self.lib.codes_get_string(handle, key.encode(), buffer, byref(length)))
        return buffer.value.decode()

    def values(self, handle, shape):
        length = c_size_t(int(np.prod(shape)))
        values = np.empty(shape, dtype="f8")
        self.check(self.lib.codes_get_double_array(
            handle, b"values", values.ctypes.data_as(POINTER(c_double)), byref(length)))
        if length.value != values.size:
            raise ValueError("Unexpected CFSR GRIB field size")
        if self.number(handle, "bitmapPresent"):
            values[values == self.number(handle, "missingValue", True)] = np.nan
        return values[::-1]

    def name(self, handle):
        code = tuple(self.number(handle, key) for key in ("discipline", "parameterCategory", "parameterNumber"))
        if code == (2, 0, 0):
            return "land"
        if code == (2, 0, 198):
            return "source_vegtype"
        if code == (2, 3, 0):
            return "source_soiltype"
        prefixes = {(2, 0, 192): "sm", (2, 3, 192): "sl", (0, 0, 0): "st"}
        if code not in prefixes or self.number(handle, "typeOfFirstFixedSurface") != 106:
            return None
        depths = []
        for surface in ("First", "Second"):
            scaled = self.number(handle, f"scaledValueOf{surface}FixedSurface")
            scale = self.number(handle, f"scaleFactorOf{surface}FixedSurface")
            depths.append(round(100 * scaled * 10.0**(-scale)))
        layer = {(0, 10): 1, (10, 40): 2, (40, 100): 3, (100, 200): 4}.get(tuple(depths))
        return f"{prefixes[code]}{layer}" if layer else None

    def read(self, path, month, names, decode=True):
        found = {}
        for message in grib_messages(path.read_bytes()):
            handle = self.lib.codes_handle_new_from_message_copy(None, message, len(message))
            if not handle:
                raise ValueError(f"Cannot open GRIB2 message in {path}")
            try:
                name = self.name(handle)
                if name not in names:
                    continue
                if name in found or self.number(handle, "dataDate") != int(month + "01"):
                    raise ValueError(f"Unexpected duplicate or date for {name} in {path}")
                if decode:
                    expected = {"Ni": 1152, "Nj": 576, "gridDefinitionTemplateNumber": 40,
                                "scanningMode": 0, "longitudeOfFirstGridPoint": 0}
                    for key, value in expected.items():
                        if self.number(handle, key) != value:
                            raise ValueError(f"Grid changed in {path}: {key}")
                    units = self.text(handle, "units")
                    if (name.startswith("st") and units != "K") or (name.startswith(("sm", "sl")) and units != "Proportion"):
                        raise ValueError(f"Unexpected units for {name}: {units}")
                    found[name] = self.values(handle, (576, 1152))
                else:
                    found[name] = message
            finally:
                self.check(self.lib.codes_handle_delete(handle))
        if set(found) != set(names):
            raise ValueError(f"Missing CFSR fields in {path}: {set(names) - found.keys()}")
        return found


def grib_messages(data):
    offset = 0
    while offset < len(data):
        start = data.find(b"GRIB", offset)
        if start < 0:
            break
        end = start + int.from_bytes(data[start + 8:start + 16], "big")
        if end <= start + 16 or end > len(data) or data[end - 4:end] != b"7777":
            raise ValueError(f"Invalid GRIB2 record at byte {start}")
        yield data[start:end]
        offset = end


def native_grid():
    from scipy.special import roots_legendre

    # Gaussian quadrature supplies exact latitude-strip areas and centers.
    nodes, weights = roots_legendre(576)
    sin_edges = np.r_[-1., -1. + np.cumsum(weights)].clip(-1, 1)
    sin_edges[-1] = 1.
    dx = 360 / 1152
    x = (np.arange(1153) - .5) * dx
    return Grid(x, np.rad2deg(np.arcsin(sin_edges))), np.arange(1152) * dx, np.rad2deg(np.arcsin(nodes))

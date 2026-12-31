"""Review pages of the MST with nectarcam."""

from . import mst_camera, mst_optics, mst_showers, mst_trigger
from .mst import NECTARCAM


def build(runs, out):
    modules = (mst_optics, mst_camera, mst_trigger, mst_showers)
    return [module.build(runs, out, NECTARCAM) for module in modules]

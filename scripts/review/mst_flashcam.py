"""Review pages of the MST with flashcam."""

from . import mst_camera, mst_optics, mst_showers, mst_trigger
from .mst import FLASHCAM


def build(runs, out):
    modules = (mst_optics, mst_camera, mst_trigger, mst_showers)
    return [module.build(runs, out, FLASHCAM) for module in modules]

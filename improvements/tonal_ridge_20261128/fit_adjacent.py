"""Use the identical blocked fitter with four additional phase features."""
import fit_patch
from phase_adjacent import ADJACENT_FEATURES


def install():
    if not all(feature in fit_patch.ALL_FEATURES for feature in ADJACENT_FEATURES):
        fit_patch.ALL_FEATURES += ADJACENT_FEATURES


if __name__=="__main__":
    install()
    fit_patch.main()

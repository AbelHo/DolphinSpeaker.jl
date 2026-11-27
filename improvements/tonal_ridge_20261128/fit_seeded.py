"""Reproduce the legacy feature ranker with a fixed boosting binning seed."""
from audio_compat import install
import fit

TRAINING_SEED = 280426


if __name__=="__main__":
    install()
    fit.HIST_PARAMS["random_state"]=TRAINING_SEED
    fit.main()

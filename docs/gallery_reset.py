"""sphinx-gallery ``reset_modules`` hook of docs/source/conf.py."""

import matplotlib


# Some example animations can embed just over Matplotlib's default 20MB
# HTML5-video limit. Sphinx-Gallery's built-in "matplotlib" reset_modules
# entry calls plt.rcdefaults() before *every* example script runs, which
# would immediately undo a plain rcParams assignment in conf.py, so
# the raised limit has to be reapplied as a reset_modules callable of its
# own, ordered right after "matplotlib" (ported from physicskit's conf.py,
# which hit this with a large particle-scatter animation).
def raise_animation_embed_limit(gallery_conf, fname):
    matplotlib.rcParams["animation.embed_limit"] = 50

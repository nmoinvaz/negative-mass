"""#559's S side: #558's gzero558_real (plant, cand, run554) at the stars of the c03 and c04 chains.  Only the width guess of a T run differs: the
accepted root's |Re s| of the star, and 1e-12 where the root sits at D's noise floor (the fit starts there; it does not decide anything)."""
import chain559_lib  # noqa: F401  (first: repoints gzero558_lib)
import gzero558_lib as G
import gzero558_real as GR


def eta_guess(key):
    r = G.d_root(key)
    return (abs(r[0]), 'root') if abs(r[0]) > G.D_FLOOR else (1e-12, 'floor')


GR.eta_guess = eta_guess

if __name__ == '__main__':
    GR.main()

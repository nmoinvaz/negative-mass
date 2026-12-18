"""Optional --key=value arguments for the radial scan scripts, removed from argv so their positional parsing is unchanged."""


def pop_opts(argv, **defaults):
    """Remove every --key=value in argv (in place) and return a dict typed like defaults. Unknown keys are an error."""
    out = dict(defaults)
    keep = [argv[0]]
    for a in argv[1:]:
        if a.startswith("--") and "=" in a:
            k, v = a[2:].split("=", 1)
            if k not in defaults:
                raise SystemExit(f"unknown option --{k} (known: {', '.join(defaults)})")
            out[k] = type(defaults[k])(v)
        else:
            keep.append(a)
    argv[:] = keep
    return out

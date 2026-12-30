"""Build an isolated EnsembleTR launcher with deferred SciPy imports in TRTools 6.1.0."""
from importlib import metadata, util
from pathlib import Path
from shlex import quote
import shutil
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    target = root / "venv" / "low-memory"
    if metadata.version("trtools") != "6.1.0":
        raise SystemExit("This optional launcher is specific to TRTools 6.1.0.")
    package = Path(util.find_spec("trtools").origin).parent
    source = (package / "utils/utils.py").read_text(encoding="utf-8")
    # Keep the original statistics code; neither function runs in EnsembleTR.
    edits = [
        ("import scipy.stats\n", ""),
        ("    return float(scipy.stats.entropy", "    import scipy.stats\n    return float(scipy.stats.entropy"),
        ("    try:\n        return scipy.stats.binom_test", "    import scipy.stats\n    try:\n        return scipy.stats.binom_test"),
    ]
    for old, new in edits:
        if source.count(old) != 1:
            raise SystemExit("Unexpected trtools/utils/utils.py. No files changed.")
        source = source.replace(old, new)
    target.mkdir(mode=0o700, parents=True, exist_ok=False)
    dest = target / "trtools"
    (dest / "utils").mkdir(parents=True)
    for name in ("__init__.py", "utils/__init__.py", "utils/common.py",
                 "utils/mergeutils.py", "utils/tr_harmonizer.py"):
        shutil.copyfile(package / name, dest / name)
    (dest / "utils/utils.py").write_text(source, encoding="utf-8")

    # Scope this partial dependency copy to one command, even when the caller
    # runs it from a different checkout or has an editable install on sys.path.
    launch = target / "MGEnsembleTR"
    entry = (f"import sys; sys.path[:0] = [{str(root)!r}, {str(target)!r}]; "
             "sys.argv = sys.argv[1:]; from ensembletr.main import run; run()")
    launch.write_text(f'#!/bin/sh\nexec {quote(sys.executable)} -B -c {quote(entry)} "$0" "$@"\n',
                      encoding="utf-8")
    launch.chmod(0o700)
    print(launch)


if __name__ == "__main__":
    main()

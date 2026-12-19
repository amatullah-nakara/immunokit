"""ImmunoKit entry point.

Setup:  pip install -r requirements.txt
Run:    python app.py
   or:  streamlit run app.py
"""
import os
import subprocess
import sys
from pathlib import Path

from immunokit.ui import main


def _inside_streamlit():
    try:
        from streamlit.runtime.scriptrunner import get_script_run_ctx
        try:
            return get_script_run_ctx(suppress_warning=True) is not None
        except TypeError:
            return get_script_run_ctx() is not None
    except Exception:
        return False


def _launch():
    cred = Path.home() / ".streamlit" / "credentials.toml"
    if not cred.exists():
        cred.parent.mkdir(parents=True, exist_ok=True)
        cred.write_text('[general]\nemail = ""\n', encoding="utf-8")
    try:
        import streamlit  # noqa: F401
    except ImportError:
        sys.exit("Streamlit is not installed. Run:  pip install -r requirements.txt")
    env = dict(os.environ, IMMUNO_LAUNCHED="1", STREAMLIT_BROWSER_GATHER_USAGE_STATS="false")
    cmd = [sys.executable, "-m", "streamlit", "run", str(Path(__file__).resolve()), "--browser.gatherUsageStats", "false"]
    sys.exit(subprocess.call(cmd, env=env))


if __name__ == "__main__":
    if _inside_streamlit() or os.environ.get("IMMUNO_LAUNCHED"):
        main()
    else:
        _launch()

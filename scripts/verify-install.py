"""Cross-check Conda's installed record and import location."""

import hashlib
import json
import os
import sys
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path
from urllib.parse import urlparse

artifact, gwflow_version, mode = sys.argv[1:]
artifact = Path(artifact)
package = "gwflow-oncoanalyzer"
record_path, = Path(sys.prefix, "conda-meta").glob(f"{package}-*.json")
record = json.loads(record_path.read_text())
url = urlparse(record["url"])
digest = hashlib.sha256(artifact.read_bytes()).hexdigest()
for name in ("gwflow-genomics", "gwflow-hmftools-redux", "gwflow-hmftools-cobalt", "gwflow-hmftools-amber",
             "gwflow-hmftools-chord",
             "gwflow-hmftools-sigs",
             "gwflow-hmftools-peach", "gwflow-hmftools-lilac",
             "gwflow-hmftools-virusbreakend", "gwflow-hmftools-virusinterpreter",
             "gwflow-hmftools-cuppa",
             "gwflow-hmftools-bamtools", "gwflow-hmftools-orange", "gwflow-hmftools-qsee",
             "gwflow-hmftools-sage", "gwflow-hmftools-pave", "gwflow-hmftools-esvee", "gwflow-hmftools-linx", "gwflow-hmftools-purple"):
    path, = Path(sys.prefix, "conda-meta").glob(f"{name}-*.json")
    dependency = json.loads(path.read_text())
    expected = {
        "gwflow-hmftools-lilac": "0.1.1",
        "gwflow-hmftools-peach": "0.1.1",
        "gwflow-hmftools-virusinterpreter": "0.1.1",
        "gwflow-hmftools-virusbreakend": "0.1.1",
        "gwflow-hmftools-redux": "0.1.1",
        "gwflow-hmftools-sage": "0.1.2",
        "gwflow-hmftools-pave": "0.1.1",
        "gwflow-hmftools-orange": "0.1.2",
        "gwflow-hmftools-cuppa": "0.1.1",
        "gwflow-hmftools-qsee": "0.1.1",
        "gwflow-hmftools-purple": "0.1.3",
        "gwflow-hmftools-linx": "0.1.2",
        "gwflow-hmftools-esvee": "0.1.2",
    }.get(name, "0.1.0")
    if (dependency["version"], dependency["build"]) != (expected, "py_0"):
        sys.exit(f"Expected {name}={expected}=py_0")
    if os.environ.get("GWFLOW_LOCAL_CHANNEL"):
        local = Path(os.environ["GWFLOW_LOCAL_CHANNEL"], "noarch", dependency["fn"])
        if hashlib.sha256(local.read_bytes()).hexdigest() != dependency["sha256"]:
            sys.exit(f"Wrong local build of {name}")
    print(dependency["fn"], dependency["sha256"])
manifest = Path(files("gwflow_oncoanalyzer") / "image-manifest.json")
if not (record["name"] == package and record["subdir"] == "noarch"
        and record["fn"] == artifact.name == f"{package}-{record['version']}-{record['build']}.conda"
        and record["sha256"] == digest and version(package) == record["version"]
        and version("gwflow") == gwflow_version and sys.version_info[:2] == (3, 12)
        and manifest.is_relative_to(Path(sys.prefix).resolve())
        and json.loads(manifest.read_text()) == {}):
    sys.exit("Installed identities differ from the selected package or environment")
if mode == "channel":
    if (url.netloc != "conda.anaconda.org"
            or url.path.lower() != f"/moma-auh/noarch/{artifact.name}".lower()):
        sys.exit(f"Unexpected channel origin {url.geturl()}")
elif url.scheme != "file":
    sys.exit(f"Unexpected local package origin {url.geturl()}")
print(f"{artifact.name} {digest} | gwflow {gwflow_version} | {manifest}")

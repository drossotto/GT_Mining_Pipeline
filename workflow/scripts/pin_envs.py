import argparse
import json
import re
import subprocess
import sys
from pathlib import Path


def solver():
    for exe in ("mamba", "micromamba", "conda"):
        if subprocess.run(["which", exe], capture_output=True).returncode == 0:
            return exe
    sys.exit("no conda/mamba on PATH")


def parse_env(path):
    """These files are simple enough to parse without pyyaml."""
    name, channels, deps, pips = None, [], [], []
    section = None
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if s.startswith("name:"):
            name = s.split(":", 1)[1].strip()
            continue
        if s.startswith("channels:"):
            section = "channels"
            continue
        if s.startswith("dependencies:"):
            section = "deps"
            continue
        if s.startswith("- pip:"):
            section = "pip"
            continue
        if not s.startswith("- "):
            continue
        item = s[2:].strip()
        if section == "channels":
            channels.append(item)
        elif section == "deps":
            deps.append(item)
        elif section == "pip":
            pips.append(item)
    return name, channels, deps, pips


def installed(exe, env_name):
    """conda and mamba disagree on --json shape; --export is stable."""
    out = subprocess.run([exe, "list", "-n", env_name, "--export"],
                         capture_output=True, text=True)
    v = {}
    if out.returncode == 0:
        for line in out.stdout.splitlines():
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("@"):
                continue
            if "==" in line:                       # pip entries
                pkg, _, ver = line.partition("==")
            elif "=" in line:                      # conda name=version=build
                pkg, ver = line.split("=")[0], line.split("=")[1]
            else:
                continue
            if pkg and ver:
                v[pkg.strip().lower()] = ver.strip()
    if v:
        return v
    out = subprocess.run([exe, "list", "-n", env_name, "--json"],
                         capture_output=True, text=True)
    if out.returncode != 0:
        print(f"  could not list packages in {env_name}: {out.stderr.strip()[:200]}")
        return {}
    try:
        data = json.loads(out.stdout)
    except json.JSONDecodeError:
        return {}
    if isinstance(data, dict):
        data = data.get("packages") or data.get("actions", {}).get("LINK", [])
    for p in data:
        if isinstance(p, dict) and "name" in p and "version" in p:
            v[p["name"].lower()] = p["version"]
    return v


def pin(dep, versions):
    m = re.match(r"^([A-Za-z0-9_.\-]+)\s*(=.*)?$", dep)
    if not m:
        return dep, False
    pkg, existing = m.group(1), m.group(2)
    if existing:
        return dep, False
    v = versions.get(pkg.lower())
    return (f"{pkg}={v}", True) if v else (dep, False)


def write_pinned(src, name, channels, deps, pips, versions):
    lines = [f"name: {name}", "channels:"]
    lines += [f"  - {c}" for c in channels]
    lines.append("dependencies:")
    changed = []
    for d in deps:
        if d == "pip":
            lines.append("  - pip")
            continue
        new, did = pin(d, versions)
        if did:
            changed.append(f"{d} -> {new}")
        lines.append(f"  - {new}")
    if pips:
        lines.append("  - pip:")
        for p in pips:
            if p.startswith("-e ") or p.startswith("--"):
                lines.append(f"      - {p}")
                continue
            m = re.match(r"^([A-Za-z0-9_.\-]+)\s*([=<>~!].*)?$", p)
            pkg = m.group(1) if m else p
            v = versions.get(pkg.lower())
            if v and (not m.group(2) or "*" in (m.group(2) or "")):
                lines.append(f"      - {pkg}=={v}")
                changed.append(f"pip {p} -> {pkg}=={v}")
            else:
                lines.append(f"      - {p}")
    out = src.with_suffix(".pinned.yml")
    out.write_text("\n".join(lines) + "\n")
    return out, changed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("envdir")
    ap.add_argument("--only", nargs="*", help="basenames to process, e.g. efe")
    ap.add_argument("--reuse", action="store_true",
                    help="skip creation if the env already exists")
    ap.add_argument("--prefix", default="pin_",
                    help="prefix for the temporary env names")
    a = ap.parse_args()

    exe = solver()
    print(f"solver: {exe}")
    files = sorted(Path(a.envdir).glob("*.yml"))
    files = [f for f in files if not f.name.endswith(".pinned.yml")]
    if a.only:
        files = [f for f in files if f.stem in a.only]
    if not files:
        sys.exit("no env files matched")

    existing = subprocess.run([exe, "env", "list"], capture_output=True, text=True).stdout

    for f in files:
        name, channels, deps, pips = parse_env(f)
        tmp = a.prefix + (name or f.stem)
        print(f"\n=== {f.name}  ->  env '{tmp}' ===")
        if a.reuse and re.search(rf"^{re.escape(tmp)}\s", existing, re.M):
            print("  exists, reusing")
        else:
            cmd = [exe, "env", "create", "-f", str(f), "-n", tmp]
            print("  " + " ".join(cmd))
            r = subprocess.run(cmd)
            if r.returncode != 0:
                print(f"  FAILED to create {tmp}; skipping")
                continue
        versions = installed(exe, tmp)
        if not versions:
            print("  could not read installed packages; skipping")
            continue
        out, changed = write_pinned(f, name, channels, deps, pips, versions)
        print(f"  wrote {out.name}")
        if changed:
            for c in changed:
                print(f"    pinned  {c}")
        else:
            print("    nothing needed pinning")

    print("\nReview the .pinned.yml files, then replace the originals:")
    print("  for f in */*.pinned.yml; do mv \"$f\" \"${f%.pinned.yml}.yml\"; done")
    print(f"Remove the temporary envs with: {exe} env remove -n {a.prefix}<name>")


if __name__ == "__main__":
    main()

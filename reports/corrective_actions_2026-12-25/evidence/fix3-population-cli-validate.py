from pathlib import Path
import re


def comments(path: Path) -> list[str]:
    lines = path.read_text().splitlines()
    result = []
    index = 0
    while index < len(lines):
        count = int(lines[index])
        result.append(lines[index + 1])
        index += count + 2
    return result


def field(comment: str, name: str) -> str:
    match = re.search(rf"(?:^| ){re.escape(name)}=([^ ]+)", comment)
    assert match is not None, (name, comment)
    return match.group(1)


root = Path("/tmp")
all_comments = comments(root / "beavyr-fix3-all.xyz")
max1_comments = comments(root / "beavyr-fix3-max1.xyz")
assert len(all_comments) == 2, all_comments
assert len(max1_comments) == 1, max1_comments
all_populations = [float(field(comment, "pop")) for comment in all_comments]
assert abs(sum(all_populations) - 1.0) < 1.0e-8, all_populations
assert field(max1_comments[0], "pop") == field(all_comments[0], "pop")
assert field(max1_comments[0], "omitted") == "1"
assert field(max1_comments[0], "omitted_pop") == field(all_comments[1], "pop")
assert (root / "beavyr-fix3-max0.xyz").read_bytes() == b""

log_root = Path("/home/peter/DevCode/Beavyr/target")
for label in ["all", "max1", "max0"]:
    text = (log_root / f"fix3-cli-{label}-final.log").read_text()
    assert "-0.00000000" not in text, label
assert "population 0.00000000, 0.0000%" in (log_root / "fix3-cli-all-final.log").read_text()
assert "population 0.21296646, 21.2966%" in (log_root / "fix3-cli-max1-final.log").read_text()
assert "population 1.00000000, 100.0000%" in (log_root / "fix3-cli-max0-final.log").read_text()
print("full populations:", all_populations, "sum:", sum(all_populations))
print("truncated comment:", max1_comments[0])
print("zero-limit output: empty; omitted population: 1.00000000")
print("all final CLI evidence checks passed")

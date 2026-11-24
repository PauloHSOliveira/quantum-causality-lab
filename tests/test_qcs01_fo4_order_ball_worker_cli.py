"""Regression for S4.29 private worker command / shared argparse contract."""
import importlib
import os
import subprocess
from types import SimpleNamespace
from pathlib import Path


def test_worker_command_reaches_guard_not_argparse(tmp_path, monkeypatch):
    scripts = Path(__file__).resolve().parents[1] / "scripts"
    monkeypatch.syspath_prepend(str(scripts))
    cli = importlib.import_module("verify_qcs01_fo4_order_ball_certificate")
    args = SimpleNamespace(report=tmp_path/"report.json", order="AABB",
                           precision_bits=96, output=tmp_path/"archive.json")
    checkpoint = tmp_path/"checkpoint.json"
    result = tmp_path/"private-result.json"
    command = cli.worker_command(args, checkpoint, result)
    assert command[command.index("--output")+1] == str(result)
    assert str(args.output) not in command
    env = os.environ.copy()
    env.pop("QCL_S425_CHILD", None)
    # Real child parser, no certificate inputs or expensive reconstruction.
    # Without the monitored-worker environment it must reach the guard.
    run = subprocess.run(command, env=env, capture_output=True, text=True,
                         timeout=30)
    assert run.returncode == 1, run.stderr
    assert "PermissionError: Monitored worker required" in run.stderr
    assert not result.exists()
    assert not args.output.exists()

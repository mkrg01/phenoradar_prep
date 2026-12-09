"""Read recent single-job AGE accounting without scanning the full history."""

import os
from pathlib import Path
import pwd
import re
import subprocess
from tempfile import NamedTemporaryFile


ACCOUNTING_TIMEOUT = 45


def recent_records(path, job, owner):
    """Select complete records for one owner/job in the accounting(5) format."""
    marker = b':' + job + b':'
    with path.open('rb') as handle:
        end = handle.seek(0, os.SEEK_END)
        for window_mib in (1, 8, 64):
            start = max(0, end - window_mib * 2**20)
            handle.seek(start)
            tail = handle.read(end - start)
            if start:
                tail = tail.partition(b'\n')[2]
            records = []
            for line in tail.splitlines(keepends=True):
                if marker not in line or not line.endswith(b'\n'):
                    continue  # The scheduler may still be appending the record.
                fields = line.split(b':', 36)
                if len(fields) < 6 or fields[3] != owner or fields[5] != job:
                    continue
                # accounting(5) stores the array task number in field 36.
                # An array may have records outside our read window.
                if len(fields) < 37 or fields[35] != b'0':
                    return []
                records.append(line)
            if records or start == 0:
                return records
    return []


def query_recent_job(job, *, run=subprocess.run, executable='qacct'):
    """Decode a small subset with qacct; return None when default lookup is needed."""
    root = os.environ.get('SGE_ROOT')
    if not root or not re.fullmatch(r'[0-9]+', job):
        return None
    path = Path(root) / (os.environ.get('SGE_CELL') or 'default') / 'common/accounting'
    try:
        if not path.is_file():
            return None
        owner = os.fsencode(pwd.getpwuid(os.getuid()).pw_name)
        records = recent_records(path, job.encode('ascii'), owner)
        if records:
            with NamedTemporaryFile() as subset:
                subset.writelines(records)
                subset.flush()
                response = run([executable, '-f', subset.name, '-j', job],
                               capture_output=True, text=True, timeout=10)
            if response.returncode == 0 and re.search(rf'^jobnumber\s+{job}\s*$', response.stdout, re.M):
                return response
    except (OSError, subprocess.SubprocessError):
        pass  # Unavailable accounting or an unsupported -f option use native lookup.
    return None

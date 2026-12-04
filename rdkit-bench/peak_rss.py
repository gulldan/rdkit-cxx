"""Usage: peak_rss.py OUT CMD... Runs CMD and writes to OUT its peak resident set size and how it ended, in the lines
of `/usr/bin/time -v` (the benchmark server has no GNU time). The numbers are the same: wait4's rusage of the child."""

import os
import sys

out, cmd = sys.argv[1], sys.argv[2:]
pid = os.fork()
if pid == 0:
    os.execvp(cmd[0], cmd)
_, status, usage = os.wait4(pid, 0)
with open(out, "w") as f:
    if os.WIFSIGNALED(status):
        f.write(f"Command terminated by signal {os.WTERMSIG(status)}\n")
    f.write(f"Maximum resident set size (kbytes): {usage.ru_maxrss}\n")
    f.write(f"Exit status: {os.WEXITSTATUS(status) if os.WIFEXITED(status) else 0}\n")

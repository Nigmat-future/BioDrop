"""Import a completed T3 review through the same validation as the Claude plugin.
No Claude hook or fake Claude event. An independent result is required at every gate.
Called directly by the T3 task-completion callback with the trusted status payload.
"""

import json
from pathlib import Path
import sys

from review import folder, require, accept
from run import verify


def completed(task):
    require(
        task["workState"] == "result_available"
        and task["status"] == "completed"
        and not task["hasPendingChildRuns"]
        and not task["hasPendingQuestion"],
        "Review is not complete",
    )
    require(
        task["taskId"].startswith("node:delegated-task:")
        and task["childThreadId"].startswith("thread:delegated-task:"),
        "Expected a delegated task",
    )
    require(
        task["childRunId"] == task["latestTerminalRunId"]
        and task["latestTerminalStatus"] == "completed"
        and task["latestTerminalSummary"] in (None, task["summary"]),
        "Inconsistent result",
    )
    result = json.loads(task["summary"])
    root = folder(Path.cwd(), result["run"])
    verify(root)
    stage = result["stage"]
    provenance = {
        k: task[k]
        for k in [
            "taskId",
            "childThreadId",
            "providerInstanceId",
            "executedModel",
            "latestTerminalRunId",
            "summary",
        ]
    }
    require(
        provenance["latestTerminalRunId"] and provenance["executedModel"],
        "No completed model run",
    )
    accept(root, result, task["childThreadId"], "T3 · biodrop:reviewer", provenance)
    print(stage, result["verdict"], result["reason"], result["limits"])


if __name__ == "__main__":
    completed(json.load(sys.stdin.buffer))

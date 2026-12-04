"""SessionStart hook (matcher "compact|resume"), configured in .claude/settings.local.json.

Puts the compaction board into the agent's context after every context compaction (and on
session resume), so the Ising Agent re-reads its live instructions and state. Read-only:
it prints JSON and changes nothing.
"""
import json
import pathlib

BOARD = pathlib.Path("/home/bojorquezluc/Harvard/phys262fp/luc/claude-mem/compaction_board.md")
text = BOARD.read_text() if BOARD.exists() else f"(compaction board missing: {BOARD})"
print(json.dumps({"hookSpecificOutput": {
    "hookEventName": "SessionStart",
    "additionalContext": "POST-COMPACTION: the Ising Agent's compaction board follows. "
                         "Read and follow it before doing anything else.\n\n" + text}}))

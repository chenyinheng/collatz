#!/usr/bin/env python3
"""Stop hook: 每次 Claude 想停下來時都擋下，要求先記錄進度、commit、push，再繼續。

逃生口（只給使用者用）：若專案根目錄存在 .claude/ALLOW_STOP 檔案，就放行停止。
"""
import json
import os
import sys

try:
    data = json.load(sys.stdin)
except Exception:
    data = {}

root = os.environ.get("CLAUDE_PROJECT_DIR") or os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if os.path.exists(os.path.join(root, ".claude", "ALLOW_STOP")):
    sys.exit(0)

reason = (
    "不要停下來，也不要問使用者。請依序：\n"
    "1. 把目前進度（做了什麼、成功/失敗、失敗原因、下一步）寫進 PROGRESS.md；\n"
    "2. git add / commit，並 git push -u origin 目前分支；\n"
    "3. 繼續做下一步；若目前方向卡住，在 PROGRESS.md 記下死路原因後換一個方向。\n"
    "遵守 CLAUDE.md：引理先用程式測試、證明寫在 proofs/、每個證明附自我審查、"
    "絕不宣稱證明了 Collatz 猜想。"
)
print(json.dumps({"decision": "block", "reason": reason}, ensure_ascii=False))

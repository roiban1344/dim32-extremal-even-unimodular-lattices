import Extremal32.Checker

/-!
# 検査器 `check` の実行ファイル

標準入力の各行「ラベル 整数528個」（Gram 行列の下三角、行ごと）について、`Extremal32.Checker.check` の結果を
「ラベル ok」または「ラベル fail」と出力する。`check G = true` なら `G` は極値（`check_correct`）。
-/

open Extremal32 Extremal32.Checker

def gramOfLower (v : Array ℤ) : Gram 32 :=
  let idx : ℕ → ℕ → ℕ := fun i j => if j ≤ i then i * (i + 1) / 2 + j else j * (j + 1) / 2 + i
  Matrix.of fun i j => v.getD (idx i j) 0

/-- 空白で区切った語。 -/
def tokens : List Char → List Char → List String → List String
  | [], cur, acc => if cur.isEmpty then acc else String.ofList cur.reverse :: acc
  | c :: cs, cur, acc =>
    if c == ' ' || c == '\n' || c == '\r' || c == '\t' then
      tokens cs [] (if cur.isEmpty then acc else String.ofList cur.reverse :: acc)
    else tokens cs (c :: cur) acc

partial def loop (h : IO.FS.Stream) (o : IO.FS.Stream) : IO Unit := do
  let line ← h.getLine
  if line.isEmpty then return
  let ws := (tokens line.toList [] []).reverse
  match ws with
  | label :: rest =>
    let v := (rest.filterMap String.toInt?).toArray
    if v.size != 528 then
      o.putStrLn s!"{label} bad-input"
    else
      o.putStrLn s!"{label} {if check (gramOfLower v) then "ok" else "fail"}"
    o.flush
  | [] => pure ()
  loop h o

def main : IO Unit := do
  loop (← IO.getStdin) (← IO.getStdout)

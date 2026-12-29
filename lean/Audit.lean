import FasterModes
import Lean.Util.CollectAxioms

/-!
Run from the lean directory with lake env lean Audit.lean after lake build.
Check the modules themselves, including private and generated declarations,
rather than selecting only exported theorems with a particular name.
-/

open Lean

set_option maxHeartbeats 0 in
run_cmd do
  let env ← getEnv
  let files ← System.FilePath.walkDir "FasterModes"
  let mut sources : Nat := 0
  for f in files do
    if f.extension == some "lean" then
      let modName := (String.intercalate "." (f.withExtension "").components).toName
      unless (env.getModuleIdx? modName).isSome do
        throwError "Source module omitted from FasterModes.lean: {modName}"
      sources := sources + 1
  unless sources > 0 do
    throwError "Run Audit.lean from the directory containing the FasterModes sources"
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  let mut used : Array Name := #[]
  let mut modules : Nat := 0
  let mut theorems : Nat := 0
  let mut checked : Nat := 0
  for modName in env.header.moduleNames, modData in env.header.moduleData do
    if (`FasterModes).isPrefixOf modName then
      if modName != `FasterModes then
        modules := modules + 1
      for info in modData.constants do
        if info.isAxiom then
          throwError "Project axiom: {info.name}"
        if info.isTheorem then
          theorems := theorems + 1
        for ax in ← collectAxioms info.name do
          unless allowed.contains ax do
            throwError "Unexpected axiom {ax} in {info.name}"
          unless used.contains ax do
            used := used.push ax
        checked := checked + 1
  unless sources = modules ∧ theorems > 0 do
    throwError "Source count {sources}, imported modules {modules}, theorem declarations {theorems}"
  logInfo m!"Checked {modules} modules, {checked} declarations, {theorems} theorem declarations (including generated ones)."
  logInfo m!"Axioms used: {used}"

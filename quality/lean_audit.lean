open Lean

private def standardAxioms : List Name := [`propext, `Classical.choice, `Quot.sound]

private def nativeDecideAxiom : Name → Bool
  | .str (.str (.str _ "_native") "native_decide") tail =>
    match tail.splitOn "_" with
    | "ax" :: indices => indices.all fun index => !index.isEmpty && index.toList.all Char.isDigit
    | _ => false
  | .str parent _ | .num parent _ => nativeDecideAxiom parent
  | .anonymous => false

run_cmd do
  let env ← getEnv
  let modules := env.allImportedModuleNames
  let whitelist := ((← IO.getEnv "PT_NATIVE_AXIOMS").getD "").splitOn "\n"
  let mut declarations := 0
  let mut admitted := 0
  let mut extra : NameMap Name := {}
  for (name, _) in env.constants do
    let some idx := env.getModuleIdxFor? name | continue
    unless (`PadeTaylor).isPrefixOf modules[idx.toNat]! do continue
    declarations := declarations + 1
    let axioms ← collectAxioms name
    for ax in axioms do
      if ax == `sorryAx then
        admitted := admitted + 1
        IO.println s!"sorryAx is reachable from {name}"
      else if !standardAxioms.contains ax &&
          !(nativeDecideAxiom ax && whitelist.contains ax.toString) then
        unless extra.contains ax do extra := extra.insert ax name
  if declarations == 0 then
    throwError "No compiled library declarations were audited. Build the PadeTaylor library first."
  for (ax, name) in extra do
    IO.println s!"Non-standard axiom {ax} is reachable from {name}"
  IO.println s!"Audited {declarations} library declarations"
  IO.println s!"LEAN_METRICS {admitted} {extra.size}"

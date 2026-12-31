open Lean

/- Metaprograms can add a declaration that the kernel never checked, for example
under `debug.skipKernelTC`. Such a declaration depends on no axiom, so the axiom
audit cannot see it. Here the kernel checks every library declaration again, on
top of the library's external imports. -/
run_cmd do
  let env ← getEnv
  let mut external : NameSet := NameSet.empty.insert `Init
  for name in env.header.moduleNames, data in env.header.moduleData do
    if (`PadeTaylor).isPrefixOf name then
      for dependency in data.imports do
        unless (`PadeTaylor).isPrefixOf dependency.module do
          external := external.insert dependency.module
  let mut declarations : Std.HashMap Name ConstantInfo := {}
  for (name, info) in env.constants do
    let some idx := env.getModuleIdxFor? name | continue
    if (`PadeTaylor).isPrefixOf env.header.moduleNames[idx.toNat]! then
      declarations := declarations.insert name info
  if declarations.isEmpty then
    throwError "No compiled library declarations were replayed. Build the PadeTaylor library first."
  let imports := external.toList.toArray.map fun name => { module := name, importAll := true : Import }
  let base ← importModules imports {} (loadExts := false)
  discard <| base.toKernelEnv.replay declarations
  IO.println s!"LEAN_REPLAYED {declarations.size}"

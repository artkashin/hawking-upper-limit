import SubcriticalDM
import Lean.Util.CollectAxioms
import Lean.Util.FoldConsts

open Lean Elab Command

/-! Inspect the environment after importing the built project, rather than
trusting a list of claims copied from documentation. -/
run_cmd do
  let env ← getEnv
  let allowed := #[`propext, `Classical.choice, `Quot.sound]
  for (name, info) in env.constants.toList do
    if (`SubcriticalDM).isPrefixOf name then
      match info with
      | .axiomInfo _ => throwError "Unexpected project axiom: {name}"
      | .thmInfo theoremInfo =>
        let axes ← collectAxioms name
        if axes.any (fun n => !allowed.contains n) then
          throwError "Unapproved theorem axioms for {name}: {axes}"
        let deps := info.getUsedConstantsAsSet.toList.filter fun n =>
          (`SubcriticalDM).isPrefixOf n && n != name
        let statement ← liftTermElabM do
          return (← Lean.Meta.ppExpr theoremInfo.type).pretty 105
        let row := Json.mkObj [
          ("identifier", toJson name.toString),
          ("statement", toJson statement),
          ("leanDependencies", toJson (deps.map Name.toString)),
          ("axioms", toJson (axes.map Name.toString))]
        logInfo m!"AUDIT {row.compress}"
      | _ => pure ()

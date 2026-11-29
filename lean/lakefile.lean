import Lake

open Lake DSL

package SingleMinus where
  version := v!"0.0.1"

require "leanprover-community" / "mathlib" @ git "v4.32.2"

@[default_target]
lean_lib SingleMinus

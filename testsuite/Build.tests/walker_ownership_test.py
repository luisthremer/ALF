#!/usr/bin/env python3
"""Exercise the walker ownership check on small source trees and on ALF."""
from pathlib import Path
import tempfile
import unittest

from check_walker_ownership import findings


class Ownership(unittest.TestCase):
    def inspect(self, source, folder="Prog", other=None):
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / folder / "example_mod.F90"
            path.parent.mkdir(parents=True)
            path.write_text(source)
            if other:
                mod = Path(root) / "Libraries" / "common" / "hidden.F90"
                mod.parent.mkdir(parents=True, exist_ok=True)
                mod.write_text(other)
            return findings(root)

    def test_explicit_and_immutable(self):
        self.assertEqual(self.inspect("""
            module example
              integer, parameter :: first = 1, fixed = first
              integer, protected :: calls
              type :: context
                 integer :: current_walker = -1
                 type(g_mirror_t), pointer :: mirror => null()
              end type context
            contains
              subroutine step(bank, lane)
                type(qmc_walker_t), target :: bank(:)
                integer, intent(in) :: lane
                type(fields), pointer :: f
                f => bank(lane)%sigma
                calls = calls + 1
                call compare(f,bank(fixed)%sigma)
                print *, "it's not a call Walker_activate(w)" ! walker_release(g,i)
                ! type(fields), save :: a
              end subroutine
            end module
        """), [])

    def test_typed_function_and_module_state(self):
        found = self.inspect("""
            module helpers
            contains
              real(kind=kind(0.d0)) function x(state)
                type(fields), intent(in) :: state
                type(fields) :: copy
                type(fields), save :: cached
              end function
            end module
        """)
        self.assertEqual(len(found), 1)
        self.assertIn("cached", found[0])

    def test_unrelated_local_scope(self):
        self.assertEqual(self.inspect("""
            module example
            contains
              subroutine timing()
                integer, save :: cursor
                cursor = cursor + 1
              end subroutine
              subroutine step(owners, cursor)
                type(qmc_walker_t) :: owners(:)
                integer :: cursor
                call use_it(owners(cursor))
              end subroutine
            end module
        """), [])

    def test_hidden_index(self):
        for decl in ("integer, save :: slot", "integer :: slot = 1", "integer slot; save slot",
                     "save; integer :: slot", "integer :: slot; !$omp threadprivate(slot)"):
            with self.subTest(decl=decl):
                text = f"""
                    subroutine step(pool)
                      type(qmc_walker_t) :: pool(:)
                      {decl.replace('; !', chr(10)+' !')}
                      call update(pool( &
                           & slot )%sigma)
                    end subroutine
                """
                self.assertTrue(self.inspect(text), decl)

    def test_module_index_and_use_rename(self):
        body = """
            subroutine run(w)
              use hidden, only: pick => cursor
              type(qmc_walker_t) :: w(:)
              call update(w(pick))
            end subroutine
        """
        self.assertTrue(self.inspect(body, other="module hidden\ninteger, protected :: cursor\nend module"))
        self.assertEqual(self.inspect(body, other="module hidden\ninteger, parameter :: cursor=2\nend module"), [])
        self.assertTrue(self.inspect("""
            module sample
              integer :: sequence, which
            contains
              subroutine step()
                associate (s => walkers(which)%sigma)
                end associate
              end subroutine
            end module
        """))

    def test_persistent_storage_and_renamed_type(self):
        for body in ("integer :: n; data n /1/", "integer :: n; common /worker/ n",
                     "integer, save :: n"):
            with self.subTest(body=body):
                self.assertTrue(self.inspect(f"""
                    subroutine run(w)
                      use qmc_walker_mod, only: owner => qmc_walker_t
                      type(owner) :: w(:)
                      {body}
                      call update(w(1+mod(n,2))%sigma)
                    end subroutine
                """))
        self.assertTrue(self.inspect("""
            module hidden
              use device_memory_mod, only: state => g_mirror_t
              type(state), pointer :: alias
            end module
        """))

    def test_independent_procedure_scope(self):
        self.assertEqual(self.inspect("""
            submodule (model) lattice
            contains
              module procedure measure
                type(field_view_t) :: lane
                integer :: position
                call measure_at(walkers(position))
              end procedure
            end submodule
        """), [])

    def test_pointer_bounds_and_explicit_targets(self):
        for bounds in ("", "(1:,1:)", "(0:n-1, 0:n-1)"):
            source = f"""
                subroutine run(w, n)
                  type(qmc_walker_t), target :: w
                  integer :: n
                  complex(kind=kind(0.d0)), pointer, save :: retained(:,:)
                  retained{bounds} => w%sigma%f
                end subroutine
            """
            with self.subTest(bounds=bounds):
                hits = self.inspect(source)
                self.assertEqual(len(hits), 1)
                self.assertIn("persistent alias retained", hits[0])
                self.assertEqual(self.inspect(source.replace(", save", "")), [])

    def test_blank_save_preserves_dummy_arguments(self):
        explicit = """
            subroutine run(w, &
                 & lane)
              save
              type(qmc_walker_t), intent(in) :: w(:)
              integer :: lane
              call update(w(lane))
            end subroutine
        """
        self.assertEqual(self.inspect(explicit), [])
        hidden = explicit.replace("run(w, &", "run(w &").replace("& lane)", "& )")
        hits = self.inspect(hidden)
        self.assertEqual(len(hits), 1)
        self.assertIn("persistent index lane", hits[0])

    def test_persistent_mirror_and_fields(self):
        for statement in ("type(g_mirror_t), pointer :: handle => null()",
                          "type(fields), save :: scratch", "type(field_view_t) :: view",
                          "type(langevin_hmc_type) :: sampler", "type(observable_owner) :: selected",
                          "integer, protected :: current_walker", "type(legacy_rng_t) :: stream",
                          "type(rng_state_t) :: snapshot", "type(philox_t) :: raw",
                          "type(philox_state_t) :: cursor"):
            with self.subTest(statement=statement):
                hits = self.inspect(f"module storage\n{statement}\nend module", "Libraries/accelerate")
                self.assertTrue(hits)
                self.assertIn("Libraries/accelerate/example_mod.F90:2:", hits[0])

    def test_saved_local_and_scalar_alias(self):
        for statements in ("type(g_mirror_t), pointer :: cache => null()",
                           "type(fields), pointer :: p; save :: p",
                           "integer, pointer, save :: index; index => w%logical_id",
                           "complex, pointer :: a(:,:) => null(); a => w%sigma%f"):
            with self.subTest(statements=statements):
                self.assertTrue(self.inspect(f"subroutine run(w)\n{statements}\nend subroutine"))

    def test_old_interface(self):
        for call in ("call Walker_activate(w)", "CALL WALKER_group_&\n &enter(group)",
                     "use group_fields_mod, only: lend", "call group_release()"):
            self.assertTrue(self.inspect(call), call)

    def test_repository(self):
        self.assertEqual(findings(Path(__file__).resolve().parents[2]), [])


if __name__ == "__main__":
    unittest.main()

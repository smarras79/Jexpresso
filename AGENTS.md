# Instructions for agents

## Project overview

- Jexpresso is a Julia codebase.
- Core solver and numerical operator code is under `src/`.
- Problem-specific setups and hooks are under `problems/`.
- Tests are under `test/`.

## Before changing code

- Inspect the relevant implementation and nearby examples before editing.
- Always look for and try to use numerical functionality that already exists in the code before creating new functionality. Reuse established numerical methods and infrastructure, including basis functions and related Galerkin/SEM machinery, where appropriate.
- Keep changes focused and preserve existing APIs and data layouts unless the requested change requires otherwise.
- Preserve unrelated working-tree changes; do not discard or overwrite them.

## Validation

- Run focused validation for changed code when requested or needed to verify the requested work.
- Keep temporary diagnostic tests standalone unless asked to register them in the main test suite.
- Report what was run and any limitations or failures.

## Git

- Do not commit, push, or discard changes unless explicitly asked.

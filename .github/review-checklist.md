### Review checklist

This checklist helps PR authors see what reviewers will usually look for, and gives reviewers a structure to follow. Not every box has to be ticked before a PR can be merged.

#### Purpose and scope
- [ ] The PR addresses one goal, and its title and/or description make that goal clear.
- [ ] All changes belong together logically; unrelated edits are left for another PR.
- [ ] The PR changes at most 500 lines of code, or there is no sensible way to split it.

#### Code quality
- [ ] The code is easy to read and follow.
- [ ] New variables, functions, and types have descriptive names that match the existing naming in Jexpresso.
- [ ] Repeated code has been factored out where this is simple to do.
- [ ] Debug output and commented-out code have been removed.
- [ ] The code follows the Jexpresso [best practices](https://jexpresso.github.io/Jexpresso/dev/features/best-practices/) and the [Julia style guide](https://docs.julialang.org/en/v1/manual/style-guide/).

#### Documentation
- [ ] New functions and types have a docstring or a top-level comment.
- [ ] Docstrings cite the relevant publications for new equations, methods, or parameterizations.
- [ ] Long or unusual sections of code are explained with inline comments.
- [ ] Comments explain why something is done, not only what is done.
- [ ] Significant changes, new features, and new user inputs are described in the PR and added to the documentation.

#### Testing
- [ ] All tests pass.
- [ ] Tests cover the new or modified code.
- [ ] New or modified tests are short, ideally under 10 seconds each.

#### Performance
- [ ] Performance-critical code is type stable and does not allocate memory.
- [ ] If the PR aims to improve performance, timings from before and after the change are posted in the PR (see the [performance notes](https://jexpresso.github.io/Jexpresso/dev/features/performance/)).

#### Verification
- [ ] Suitable tests or benchmark problems show that the code gives correct results.
- [ ] If the PR adds equations or numerical methods, a convergence study has been run and its results are posted in the PR.
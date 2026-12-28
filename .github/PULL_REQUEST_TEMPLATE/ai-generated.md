<!-- THE STANDARD IS MUCH HIGHER FOR AI-GENERATED PULL REQUESTS

     Contributors from outside the project must use this template if an AI tool
     wrote any part of the code, the tests or this text.  It does not apply to
     the maintainers and the original developers of MrBayes.

     An AI tool can write a convincing change in a few minutes, whether or not
     it is correct.  Reviewing it can take us hours.  MrBayes is used for
     research, and a mistake may give wrong results without anyone noticing.
     We therefore expect you to have reviewed and tested the change thoroughly
     before you submit it.

     We close pull requests that don't meet every requirement below, or that
     leave out any of the sections, without reviewing them. -->

## AI-generated pull request

### Requirements
<!-- Tick a box only if you have done this yourself.  An AI tool must not tick
     them for you. -->
- [ ] Before submitting this, I created a new issue about the problem, or commented on an existing one, and said that I would like to submit a pull request. A maintainer answered that I may.
- [ ] I have read every changed line, I understand all of it, and I can explain why it is correct.
- [ ] I will answer review comments myself, in my own words.
- [ ] `make check` passes with exactly this code, both with and without MPI.
- [ ] There is a test that fails without the change and passes with it, or I explain under "Tests" why there can't be one.
- [ ] The change does only what is needed to resolve that issue, and follows the style of the surrounding code.
- [ ] I have not changed the manual or `NEWS`.
- [ ] I have searched the manual for what I change, and list below anything that is no longer correct.
- [ ] I have no other AI-generated pull request open here.

### Issue that this pull request resolves
Fixes #

### Use of AI
<!-- Which tools did you use, and for what? -->

### The change, in your own words
<!-- Say what was wrong, and why this is the right way to correct it.  Write
     this yourself.  Do not paste text from an AI tool. -->

### Your use of MrBayes
<!-- Say what you use MrBayes for, and how the problem affects you.  If you
     don't use MrBayes, say so, and say why you want to make this change. -->

### Effect on the results of analyses
<!-- Can the change affect likelihoods, sampled values or trees?  Compare the
     program with one built from "develop" without the change, using
     "maintenance/compare-versions.sh", and explain any differences. -->

### Effect on the manual
<!-- Search "doc/manual/src/Manual_MrBayes_v3.2.tex" for what you change.
     Quote anything that is no longer correct, but do not change it. -->

### Tests
<!-- Give the commands that you ran, including "configure" with its options,
     the end of their unedited output, and the operating system and compiler.
     Also say what you did not test. -->

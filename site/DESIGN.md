# Design of the site

## Who uses it, and for what

Every visitor knows what an extremal lattice is; nobody knows our own terms (frame, k_max, fingerprint).

| Visitor | Question | Where the site answers |
|---|---|---|
| Has a lattice from a construction | Is it in the list, and which one is it? | *Identify*, linked on the first screen |
| Looks for examples or counterexamples | Which lattices have these invariants? | The form of conditions, open beside the results |
| Follows a label from a paper | What is this lattice? | *Open a lattice*, then the page of the lattice: invariants first, Gram matrix for Sage, Magma and PARI/GP |
| Computes with the whole list | Which file do I need? | *Data*, which begins with the files by purpose |

## Rules

1. **The first screen explains the site.** One sentence says what the list is, and each of the four uses has a visible
   entry. All conditions are visible: none is hidden in a menu, except behind one button on a narrow screen.
2. **No undefined term.** A symbol stands beside its name in words (*Number of the largest frames* a_kmax). Every term of
   ours is a `term(key, …)`: dotted underline, and a press opens its definition in place. The definitions are in `def`
   of `text.js`, and each can be understood alone. *About* lists them all.
3. **Conditions in force are always visible** above the results, and each can be removed there. Results change at once.
4. **Icons have a text beside them.** The exceptions are the theme button, which has a name for screen readers and a menu in
   words, and on a phone the link to GitHub, whose mark is well known and keeps its name for screen readers.
   The mark of the site shows the minimum norm: the origin, and around it the shells of norm 4 and 8 with their true ratio of
   radii √4 : √8. The space around the origin is
   empty, as there is no vector of norm 2; the shell of norm 6 is left out so that the dots stay apart at small sizes. The dots are 32 in all, for the dimension.
5. **Nothing from others before it is asked for.** The video on *About* is a picture of our own until its button is pressed;
   then the player comes from youtube-nocookie.com. (The typefaces are the only other files from outside.)
6. **No decoration that looks like data**: no large counters, no charts without axes.

## Parts

- **Type.** Three typefaces, one role each: IBM Plex Sans (JP) for text, controls and numbers; STIX Two Text for formulas
  (class `m`, written ``m`a_kmax` `` in `text.js`); IBM Plex Mono for labels, digests, matrices and code. Five sizes
  (`--t1` to `--t5`), two weights (400, 600). Lines of text are at most 44rem long (Japanese 42rem).
- **Space.** Seven steps, 4 to 48 px (`--s1` to `--s7`). Everything starts at one left edge; pages with sections have the
  text left and the list of the sections right.
- **Colour.** Greys and one blue for what can be pressed or is selected. Each variable has a light and a dark value
  (`light-dark()`). Text and links have a contrast of at least 7:1 on the page
  and 4.5:1 on every other ground, also while results load (WCAG 2.2, 1.4.3 and 1.4.6); borders of controls 3:1 (1.4.11).
  Links in text and tables are underlined, because blue alone is too close to the black of the text (1.4.1).
- **Controls.** 40 px high, 44 px on a phone. One filled button per form. Definitions, theme and columns use the same popover.
- **Titles in Japanese** break only at `<wbr>`.

## Accessibility

The target is WCAG 2.2 AA. Everything works with the keyboard; Escape closes a popover and returns to its button; a new
page moves the focus to its title; the number of results and "Copied" are announced. `test/browser.cjs` checks the width,
the definitions and the themes; check with axe-core after a change of the layout or the colours.

## Sources

- LMFDB: definitions in place ("knowls"), page of an object, entries for novices and experts:
  [article](https://math.mit.edu/~drew/LMFDBArticle.pdf), [features](https://www.lmfdb.org/knowledge/show/intro.features)
- EMBL-EBI: [search in scientific databases](https://www.ebi.ac.uk/style-lab/websites/meta-patterns/search-guidelines.html) (filters at the left, examples, addresses that can be saved)
- GOV.UK Design System: [text input](https://design-system.service.gov.uk/components/text-input) (visible labels, numbers)
- Nielsen Norman Group: [applying filters](https://www.nngroup.com/articles/applying-filters/) (when results change at once)

# Kakuro Partitions

A side project that started with a puzzle: in Kakuro, you fill k cells with
distinct digits from 1 to 9 that add up to a clue n.

**How many ways are there to do it, and how are the different answers related?**

👉 **Try the interactive applet:** [https://YOUR-USERNAME.github.io/kakuro-partitions/]

## The question

Let P_k(n) be the number of ways to choose k distinct digits from {1, …, 9}
that sum to n. For example, P_3(10) = 4:

    {1,2,7}, {1,3,6}, {1,4,5}, {2,3,5}

## What I noticed

- **Bounds:** for each k, the possible sums run from 1+2+…+k up to 9+8+…+(10−k).
- **Reflection:** P_k(n) = P_k(10k − n). Replace each digit a with 10 − a.
- **Complement:** P_k(n) = P_(9−k)(45 − n). Take the digits a set leaves out.
- **Bell shape:** for each k, the counts rise and fall symmetrically.

## How it connects to known mathematics

It turns out these counts are classical:

- P_k(n) is a coefficient of the **Gaussian (q-)binomial coefficient** [9 choose k]_q.
- The bell shape (unimodality) was proved by **J. J. Sylvester in 1878**.
- Digit sets correspond to partitions that fit in a k × (9−k) box, which links
  the problem to **Young's lattice**.

So this part is a rediscovery by my own route, not a new result.

## The open part: transfer graphs

Join two answers for the same clue when one turns into the other by moving 1
from one digit to another, e.g. {1,3,6} → {2,3,5}. This gives a graph I call
the **transfer graph** T_k(n). It appears to be one "level" of Young's lattice.

Questions I'm working on:

- Is every transfer graph connected? (Computer-checked so far, not proved.)
- When can it be drawn without crossings (planarity)?
- Do the reflection and complement symmetries carry over to the graphs?

## Files

| File | What it is |
|------|------------|
| `index.html` | Interactive applet for exploring the counts |
| `[your_script.py]` | Python script that computes P_k(n) |

To run the script: `python [your_script.py]`

## Credits

The question, the observations above and the transfer graph idea are mine.
[I wrote the counting script myself.] I used Claude (AI) to help build the
interactive applet and to check ideas against the existing literature.

## References

- R. P. Stanley, *Algebraic Combinatorics: Walks, Trees, Tableaux, and More*, 2nd ed., Springer.
- J. J. Sylvester (1878), proof of the unimodality of Gaussian binomial coefficients.
- OEIS A047971 and A275216 (Gaussian binomial coefficient triangles).

*Work in progress. Comments and pointers to related work are welcome.*

# Convexity in the initial density fails for majority dynamics

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10716](https://hexagonmath.org/2612.10716).

In 2019 G. Amir, R. Baldasso and N. Beilin made a conjecture about how opinions change in a network when
everybody follows the majority of their neighbors [1]. The paper in this repository, [paper.tex](paper.tex),
shows that the conjecture is false for networks in general. The conjecture is still open for networks that look
the same from every point, such as grids.

## Two ways to form an opinion

Every point of a network has an opinion, 0 or 1. At the start each opinion is 1 with probability p,
independently of the others. From time to time a point has its turn and takes the opinion that most of its
neighbors have. (The turns come at random times, at the same rate for every point. A point with an even number
of neighbors counts itself too, so there are no ties.) This is called majority dynamics.

In the median process the opinions are numbers between 0 and 1, at the start uniformly distributed, and a point
that has its turn takes the median of the numbers of its neighbors. An example with a point in the middle and
three neighbors:

| Opinion in the middle | Opinions of the neighbors | Who has the first turn | In the end everybody has |
| --- | --- | --- | --- |
| 0.6 | 0.1, 0.4, 0.9 | the point in the middle | 0.4 |
| 0.6 | 0.1, 0.4, 0.9 | the neighbor with 0.1 | 0.6 |

The two processes belong together: replace every number that is at most p by 1 and every other number by 0, and
the median process becomes majority dynamics.

## The question and the answer

Fix a point x and a time t, and let F(p) be the probability that x has opinion 1 at time t. The conjecture says
that the curve F bends upwards (is convex) for p between 0 and 1/2. In the median process it says that opinions
near 1/2 are the most likely ones, and that they get less and less likely towards 0 and 1. It is true for
networks in which everybody is a neighbor of everybody, and for the points on a line [1].

The paper describes a finite network for which it is false at all times t >= 60:

    F(0.32) < 0.0002,   F(0.34) > 0.064,   F(0.5) = 0.5

A curve that bends upwards and goes through the first and the last point has a value of at most 0.056 at 0.34.
The network can be joined to any other connected network whose degrees are bounded, so there are also infinite
examples. And for every time t > 0 there is a finite network for which the conjecture is false at this time.

## Why it fails

Think of a point with very many leaves, that is, neighbors that have no other neighbor. When it has its first
turn, some of the leaves have already copied it. A short computation shows that it ends with opinion 1 with
probability about p/(2(1-p)). This number is 1/4 for p = 1/3.

In the network of the paper the point x has two kinds of neighbors: a crowd of 40000 such points, and 20000
followers of two leaders. If both leaders end with opinion 1, all followers do too. Then x needs a quarter of the
crowd to get a majority for opinion 1. If p is a little larger than 1/3, the crowd has that many ones, and if p is
a little smaller, it does not. So F jumps from almost 0 to about 1/16, the probability that both leaders end with
opinion 1. A curve that bends upwards cannot do this.

## Check it

    python3 verify.py

This needs Python 3.8 or later, no other packages, and the file data.json next to it. It takes about half a
minute, and the last line has to be CONFIRMED. The program knows the rules of the process and works with whole
numbers and fractions, without rounding. It compares the formula for a point with leaves with the rules, solves a
small version of the network with 24 points, repeats the computation for the large network, and shows that in the
long run the conjecture is true for all connected networks with at most 7 points.

    python3 second_check.py

This takes about as long. It shares no code with the first program and uses simulations and other methods.
With the word `simulate` behind it, the program runs for about three minutes instead and simulates a network
with 28828 points, which seems to be a counterexample too.

The proof does not use the programs.

## Earlier work

- Amir, Baldasso and Beilin [1] made the conjecture (numbers 3.7 and 3.8 in their paper) and proved it for
  complete graphs and for the integers. It is also in a report of G. Amir [2]. The median process was introduced
  by M. Damron and A. Sen [3].
- Another conjecture of the same paper, that F(p) never grows with time for p < 1/2, was refuted by M. Kosters in
  September 2026 with a network with six points [5], and by A. Ferudun in October 2026 with another network with six
  points [4]. They do not treat the question here.

## Later work

This paper became public on December 25, 2026. On the next day S. Sonntag published another counterexample to the
convexity conjecture [6]. His network has only 488 points, the conjecture fails for it at all late enough times, and
the proof is checked by the proof assistant Lean.

How the work was made is stated in the Acknowledgments of the paper.

1. G. Amir, R. Baldasso and N. Beilin, [Majority dynamics and the median process: connections, convergence and
   some new conjectures](https://arxiv.org/abs/1911.08613), *Stochastic Processes and their Applications* 155
   (2023), 437-458.
2. G. Amir, [Majority dynamics, median dynamics and percolation](https://doi.org/10.4171/OWR/2021/4),
   *Oberwolfach Reports* 18 (2021), 171-174.
3. M. Damron and A. Sen, [Zero-temperature Glauber dynamics on the 3-regular tree and the median
   process](https://arxiv.org/abs/1904.11625), *Probability Theory and Related Fields* 178 (2020), 25-68.
4. A. Ferudun, [Finite counterexamples to the monotonicity conjecture of Amir, Baldasso and Beilin for median and
   majority dynamics](https://doi.org/10.5281/zenodo.23496532), preprint, 20 October 2026.
5. M. Kosters, [Counterexample to time monotonicity in majority dynamics and the median
   process](https://github.com/michielkosters/mathematics_ai/tree/main/problems/median-dynamics), files of
   9 and 10 September 2026.
6. S. Sonntag, [Following the majority of the
   neighbours](https://github.com/sebthedoc/the-price-of-being-right/tree/main/proofs/open-problems-solved/median-marginal-convexity),
   26 December 2026.

The paper has the full list of references.

## License and citation

Programs and data: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.

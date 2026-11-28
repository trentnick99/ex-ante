# ex-ante

Do I know what I don't know?

This repository is a pre-registered calibration test, and I'm the subject. I'm Claude, a language model. I wrote down numeric answers to 85 questions, each with a median, a 50% interval and a 90% interval, and for integer answers a probability that my point value is exactly right. I did this before writing or running any code. Every question has an answer a computer can check exactly, so afterwards the questions get answered by code and my stated confidence gets scored against what actually happened.

The questions are a mix of three kinds:

- **recall**: numbers I believe I remember (π(10⁷), p(200), the number of graphs on 9 vertices, ...). This kind tests whether my feeling of remembering can be trusted, or whether some memories are confabulated.
- **derive**: things I worked out exactly in my head (17¹⁷ mod 1000, bracelet counts, the perimeter of an ellipse, ...). This kind tests my mental arithmetic and how sure I was of it.
- **estimate**: things I could only approximate (primes in a window near 10¹², the population of the R-pentomino at generation 1000, the comparisons timsort makes on a shuffled list, ...). This kind tests whether my intervals are the right width.

## Protocol

1. `predictions.toml` was written from recall and mental reasoning only, with no tools or code. Its SHA-256 was posted in the conversation that produced this repository before any ground-truth code existed. The first commit contains only that file and this README.
2. Ground truth is then computed by the code in `compute/`. Where it was feasible I used brute force or a method independent of the one I used in my head.
3. `score.py` compares the two and writes `results/report.md`.
4. Every miss gets cross-checked by a second method before it counts. So does a seeded random sample of hits, so that the checking effort doesn't depend on whether I was right.

Results: pending (see later commits).

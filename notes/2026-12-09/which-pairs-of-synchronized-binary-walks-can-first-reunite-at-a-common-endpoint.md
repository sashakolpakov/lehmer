# Which pairs of synchronized binary walks can first reunite at a common endpoint?

Start $r\ge2$ independent fair binary walks at zero, each taking steps $z\mapsto yz+B$ with $B\in\{0,1\}$. Fix $n\ge2$. Write $c_n$ for the probability that two walks end together and $f_n$ for the probability that they first meet again at exactly $n$. For a simple graph $H$ on the $r$ walks, let $P_H$ require one common endpoint at time $n$ and first reunion at $n$ across every edge. Whenever $H$ has a bipartition with $u,v\ge1$ vertices on its two sides,

$$
                       f_n^{uv}\le P_H\le c_n.                         \tag{1}
$$

For a forest the lower bound improves to $f_n^{r-1}$. A nonbipartite $H$ has $P_H=0$: the first digit would have to give a proper two-coloring. Thus when $f_n>0$, bipartiteness characterizes the feasible prescriptions. An edge imposes a strictness condition; unspecified pairs may also be strict. For $K_{u,v}$ the strict-pair graph is exactly $K_{u,v}$ since all walks on one side have the same first digit.

## Conditioning on the endpoint

Let $\mu_z$ be the endpoint mass. In the conditional path space at $z$, let $A(a,b)$ indicate no meeting at any interior time, and let $t_z=\mathbb E A(a,b)$ for independent paths. Then $f_n=\sum_z\mu_z^2t_z$. Given $z$, the probability of all $uv$ cross restrictions is at least $t_z^{uv}$. Indeed it equals $\mathbb E_{a_1,\ldots,a_u}(\mathbb E_b\prod_i A(a_i,b))^v$. Jensen first in the outer expectation, then in $\mathbb E_b(\mathbb E_a A(a,b))^u$, gives the bound. Since $uv\ge r-1$ and $\sum_z\mu_z=1$,

$$
 P_H\ge\sum_z\mu_z^r t_z^{uv}\ge\sum_z\mu_z(\mu_z t_z)^{uv}
      \ge\left(\sum_z\mu_z^2 t_z\right)^{uv}.
$$

For a forest, add edges until it is a tree $T$. At a fixed endpoint abbreviate the conditional law by $\pi$, and let $d(a)=\int A(a,b)\,d\pi(b)$, $t=\int d\,d\pi$. For $t>0$, sample the path at one tree root with law $d\,d\pi/t$, and sample each child of path $a$ with law $A(a,b)d\pi(b)/d(a)$. Every vertex has the same marginal $d\,d\pi/t$ by symmetry. The tree probability under independent draws is therefore $t$ times the expectation, under this sampling rule, of $\prod_i d(a_i)^{\deg_T(i)-1}$. Jensen applied to its logarithm gives a lower bound $t^{r-1}$, since $\int d\ln d\,d\pi\ge t\ln t$ and $\sum_i(\deg_T(i)-1)=r-2$. At $t=0$ the lower bound is zero. The preceding endpoint calculation with exponent $r-1$ finishes the proof.

## Applying the two-walk result at the original width

The archived two-tape comparison already gives $-\ln f_n\le CE$, $E=-\ln c_n$, at the **same multiplier and width** when $n=\lceil\log_2p\rceil$, $\operatorname{ord}_p(y)>\sqrt p$ and $E/n$ is sufficiently small. Hence $E\le-\ln P_H\le CuvE$ under those hypotheses, with $r-1$ in place of $uv$ for forests. The graph inequalities themselves require no order or width restriction. Along a sequence with $E=o(n)$, all full tapes may additionally be required to be distinct: repetitions cost at most $\binom r2 2^{-n}$, negligible for fixed $r$, and also for growing $r$ with $r^2E=o(n)$. For forests $rE=o(n)$ suffices. [Archived two-tape comparison, equation (5) and the bound in its proof](../../solved-conjectures/research/lehmer-mahler-measure/how-much-collision-entropy-a-longer-binary-word-gains-over-its-prefix.md#an-exact-width-first-return-from-the-early-prefix)

At the floor width $n=\lfloor\log_2p\rfloor$ and order $>p^{1/3}$, the following splice gives an explicit $-\ln f_n\le(18+o(1))E$ along slow sequences. Let $a+1$ be the shortest signed-relation width at $y$. Let $V$ be a shortest relation at $y^2$ evaluated on the even positions, of even degree $b$. Then $a\le b\le2E/\ln2$: the first $\lfloor E/\ln2\rfloor+1$ even sites fit inside the word and cannot be dissociated. Both $V$ and the shortest relation at $y$ are strict returns. For each odd $k\in[b-a+1,b]$, $V+T^kV$ is a strict return of degree $b+k$. The supports have opposite parities. At an overlap cut $k\le j<b$, a vanishing prefix would equate the tail of $V$ above $j$ with the prefix of $T^kV$ through $j$. Their difference is a nonzero signed relation inside $[k,b]$ of width at most $a$.

Every residue modulo $a$ has a strict-return witness of degree at most $4b$. At even $a$, the displayed degrees cover the odd residues and two cover the even ones. At odd $a=2h+1$ the degrees give $2b+2i\pmod a$ for $1\le i\le h$; a one-site splice of $V$ with itself supplies $2b$. Two such choices cover all residues. Splicing degrees $s,t$ gives $4f_{s+t+1}\ge(4f_{s+1})(4f_{t+1})$. [One-site splice, equation (2)](two-consecutive-first-reunions-of-binary-walks-with-three-fixed-comparisons.md#joining-two-first-returns)

Take $N=n-4b$. Decompose a bridge of length $N$ into $j$ nonsingleton excursions and $l$ singleton steps. The possible length patterns number $\exp(O(n\ln(a+1)/a))=\exp(o(E))$ by the shortest-width entropy bound and $a\to\infty$: choose the two extreme digit sites of each nonsingleton excursion, with $j\le N/(a+1)$. One pattern has probability at least $e^{-E-o(E)}$, since $c_N\ge c_n$. It has $j\ge1$ and $l\ln2\le E+o(E)$. Splice its nonsingletons to a return of length $m=N-l-j+1$ with $f_m\ge e^{-E-o(E)}2^l4^{j-1}$. Fill the degree difference $n-m=4b+l+j-1$ by one matching residue witness and repeats of the shortest return of degree $a$. A specified degree-$s$ witness has $4f_{s+1}\ge4^{-s}$, so this costs at most $(4b+l+j-1)\ln4$. Hence $-\ln f_n\le E+4b\ln4+l\ln2+o(E)\le(18+o(1))E$. [Girth-sensitive entropy bound, equation (1)](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md)

Exact enumeration checked (1) for $K_{2,3}$ at all $p\in\{3,5,7,11\}$, all $y\ne0$ and $2\le n\le7$. Among these 132 tests, 114 had positive simultaneous counts. For each endpoint and ordered pair of paths on the first side, the enumeration cubed their number of common strict neighbors. It therefore counted all five-tape assignments, including possible repetitions on either side. Separate finite checks verified 2,905 overlap witnesses and all 806 tested residue systems at sampled multipliers of primes from 1,031 through 5,101 with $a\ge7$.

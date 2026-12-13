# How many vertices capture half of the closed binary walks?

Let $P$ be the directed affine walk on the prime field that sends $x$ to either $yx$ or $yx+1$ with equal probability. For any set $B$ of vertices let $P_B$ be its principal submatrix. Paths lose their mass on leaving $B$. Fix $n$ with $y^n\ne1$. Let $h_n$ be the Shannon entropy, in nats, of the ordinary binary endpoint $\sum_{i<n}b_i y^i$, and $S_n$ its support. Define
$$
 L_n(s)=\max_{|B|\le s}\mathop{\rm tr}(P_B^n),\qquad
 k_{1/2}=\min\{s:L_n(s)\ge1/2\}.
$$
The trace measures the fraction of **complete closed tapes** retained, including their intermediate vertices. There are absolute constants such that
$$
 h_n-O(\sqrt{h_n+1})\le \ln k_{1/2}
 \le h_n+O\big(\sqrt{h_n\ln(2n)}+\ln(2n)\big).
$$
In particular at $n=\lfloor\log_2p\rfloor$, uniformly over every $y$ of order greater than $p^{1/3}$, $\ln k_{1/2}=(1+o(1))h_n$. Here the every-prime independent-position estimate gives $h_n\gg n(\ln\ln n/\ln n)^3$ by conditioning on the other sites. The conjectural positive lower bound for $h_n/n$ at every eligible multiplier on a density-one set is equivalently a fixed exponential lower bound on the number of vertices needed to retain half the closed tapes. Indeed $h_n\le\ln|S_n|$. Conversely a fixed exponential support implies linearly many dissociated sites by Sauer–Shelah on lexicographically first representatives and hence linear entropy. [Independent positions at every prime, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset) · [Finite-field criterion](https://arxiv.org/pdf/1810.13363#page=3)

## The trace threshold at a single multiplier

A uniform binary tape with these $n$ letters has exactly one closed starting point $X$, by solving its fixed-point equation. Let $\mu$ be its law, the original fair endpoint law scaled by $1/(1-y^n)$. The support is $Z_n=S_n/(1-y^n)$. Cyclic rotation of the tape preserves its law, so every visited vertex has marginal $\mu$. Each tape contributes exactly $2^{-n}$ to the full trace, and contributes to the killed trace precisely if every visited vertex lies in $B$. For $Q_n(s)$ the sum of the $s$ largest masses of $\mu$, this gives
$$
 1-n(1-Q_n(s))\le L_n(s)\le Q_n(s).
$$
The upper bound tests just the initial vertex. For the lower bound take the $s$ heaviest vertices and sum escape probabilities over the $n$ visits. At trace one the smallest possible set is exactly $Z_n$. [Closed walks and full trace](../../solved-conjectures/research/lehmer-mahler-measure/closed-binary-walks-and-the-spectral-radius-on-small-sets.md)

The information $F=-\ln\mu(X)$ has mean $h=h_n$. The concentration inequality for independent fair binary sums in an abelian group gives $\Pr(|F-h|>t)\le2\exp[-c\min(t^2/h,t)]$ with an absolute $c>0$. Endpoint scaling preserves this law. For $t>0$ write $b(t)=2\exp[-c\min(t^2/h,t)]$, decreasing $c$ if necessary to allow weak tail inequalities. If $\ln s\le h-2t$, then any $s$ vertices have mass at most $b(t)+e^{-t}$, by splitting at $F=h-t$. If $\ln s\ge h+t$, the vertices with $F\le h+t$ fit and carry mass at least $1-b(t)$. Consequently
$$
 L_n(s)\le b(t)+e^{-t}\quad(\ln s\le h-2t),\qquad
 L_n(s)\ge1-n b(t)\quad(\ln s\ge h+t).
$$
These are finite bounds at the observed width. Choose $t=C\sqrt{h+1}$ below the transition and $t=C(\sqrt{h\ln(2n)}+\ln(2n))$ above it to obtain the median bounds, absorbing integer rounding. [Information-content concentration, equation (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md)

## A level set of near-Shannon size with small boundary

For $b\in\{0,1\}$ write $T_bx=yx+b$ and define $\partial B=\sum_b |T_bB\mathbin{\triangle} B|$. Set $\Delta_n=h_n-h_{n-1}$ with $h_0=0$. There is a single superlevel set $B$ of $\mu$ satisfying
$$
 |\ln|B|-h_n|\le C\sqrt{h_n+1},\qquad \frac{\partial B}{|B|}\le C\sqrt{\Delta_n}.
$$
It lies in the actual closed-vertex set $Z_n$. To prove this, condition the first step on its fair letter $b$. Let $\mu_b$ be the conditional starting law. The conditional next law is $T_b\mu_b$. Both unconditional marginals are $\mu$. The conditional laws have entropy $h_{n-1}$ because fixing the bit leaves an invertible affine image of the other $n-1$ digits. The mutual information identity therefore gives
$$
 \tfrac12\sum_b D(\mu_b\Vert\mu)
 =\tfrac12\sum_b D(T_b\mu_b\Vert\mu)=\Delta_n.
$$
Here $D$ denotes relative entropy and $T_b$ on measures denotes push-forward. Pinsker's inequality, Jensen and the triangle inequality give $\sum_b\|T_b\mu-\mu\|_1\le4\sqrt{2\Delta_n}$. Also $\Delta_n\le h_n/n$ since the successive entropy increments decrease by data processing. [Stationary cyclic edge law](../../solved-conjectures/research/lehmer-mahler-measure/closed-binary-walks-and-the-spectral-radius-on-small-sets.md#the-forward-walk-killed-on-leaving-a-set)

For $B_u=\{z:\mu(z)\ge u\}$ one has $\int |B_u|\,du=1$ over positive levels, and $\int\partial B_u\,du=\sum_b\|T_b\mu-\mu\|_1$. Let $a=C\sqrt{h+1}$ for a sufficiently large absolute $C$. The levels $u<e^{-h-a}$ carry at most $\Pr(F>h+a/2)+e^{-a/2}$ of the first integral. This follows from $\sum_z\min(\mu(z),e^{-h-a})$ by separating the at most $e^{h+a/2}$ points carrying the larger masses. The levels with $|B_u|<e^{h-2a}$ carry at most the total measure of the $\lfloor e^{h-2a}\rfloor$ heaviest points, hence at most $b(a)+e^{-a}$. Their union has integral below $1/2$. Averaging on the remaining levels supplies the boundary inequality; their sizes are between $e^{h-2a}$ and $e^{h+a}$. This estimate concerns the boundary of a level set. The initial trace threshold controls the full closed trajectories.

## One set retaining the trajectories with small boundary

For $0<\epsilon\le1/2$ set $a=C(\sqrt{h_n\ln(2n/\epsilon)}+\ln(2n/\epsilon))$. The typical set $\{z:\mu(z)\ge e^{-h_n-a}\}$ retains trace at least $1-\epsilon$. Let $C_0$ consist of all vertices visited by the closed tapes entirely inside this set. It still retains the same trace and has size at most $e^{h_n+a}$. Put $D_R=S_R-S_R$. For every integer $R\ge1$ there is a set $B$ reachable within $R$ forward steps from these retained cycles with
$$
 \mathop{\rm tr}(P_B^n)\ge1-\epsilon,\qquad
 \ln |B|\le h_n+a+\ln|D_R|,\qquad
 \frac{\partial B}{|B|}\le 4\big(|D_R|^{1/R}-1\big).
$$
Indeed put $C_j=\bigcup_{i\le j}T_{\{0,1\}^i}C_0$, with $i=0$ included. From any $x\in C_0$, following one of its retained periodic tapes gives an actual reference path staying in $C_0$ for arbitrarily many steps. At time $i$ any other forward path from $x$ differs from this reference by an element of $D_i\subseteq D_R$. Hence $C_R\subseteq C_0+D_R$. Some $j<R$ satisfies $|C_{j+1}|/|C_j|\le |D_R|^{1/R}$. Taking $B=C_j$, each $T_b B\setminus B$ has cardinality at most $|C_{j+1}|-|C_j|$. Bijectivity of $T_b$ gives the factor four.

At every slow sequence with $\ln|S_n|=o(n)$, take $R=n$ and fixed $\epsilon$. Then $\ln|D_n|\le2\ln |S_n|=o(n)$, so this same set has subexponential size, vanishing relative boundary and retains at least $1-\epsilon$ of all closed $n$-step tapes. For specified nontorsion unit lifts with log Mahler measure $H\to0$, degree $d\le n$ and $d\ln(2n)=O(a)$, one may take $R=\lceil a/H\rceil$ at fixed $\epsilon$. A box count of native signed sums gives $\ln|D_R|\le RH+O(d\ln(2R))$ at every reduction. At an embedding the signed digits lie in a disk of radius $R\max(1,|\sigma\alpha|)^{R-1}$, and small unit cells contain at most one algebraic integer by the norm of a difference. Dobrowolski's estimate ensures $\ln(2R)=O(\ln(2n))$ here. Thus this same $B$ has $\ln |B|=h_n+O(a)$ and relative boundary $O(H)$, with the lower size bound following from its retained trace. For general high-order multipliers the displayed finite tradeoff gives the overhead at the chosen scale $R$. [Dobrowolski's estimate](https://doi.org/10.4064/aa-34-4-391-401)

Exact enumeration at the odd primes through 13, all nontrivial multipliers and widths through eight with $y^n\ne1$ gave 188 cases. Subset zeta transformation of the exact visit-set counts tested both trace bounds at all 2,156 vertex budgets. All 372 distinct positive-mass threshold tests and 1,480 integer level contributions agreed with the cycle and coarea identities. Direct path enumeration checked $C_R\subseteq C_0+D_R$ in 1,510 retained-cycle expansions.

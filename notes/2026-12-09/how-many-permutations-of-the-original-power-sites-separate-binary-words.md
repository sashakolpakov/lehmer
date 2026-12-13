# How many permutations of the original power sites separate binary words?

Let $p$ be an odd prime, $y\ne0$ in $\mathbb F_p$, $Y(w)=\sum_{i<n}w_i y^i$, and $E=-\ln\Pr(Y(W)=Y(W'))$ for independent fair words. Let $\pi_1,\ldots,\pi_k$ be independent uniform permutations of the $n$ sites. Read the same input word at the same multiplier in each of these orders. For fixed permutations let $C_k$ be the collision probability of the joint observation. Every scalar has exactly the original fair endpoint law and takes values in the original $S_n(y)$.

In the range $E/\ln(n+1)\to\infty$ and $kE=o(n)$,
$$
             -\ln\mathbb E_{\pi}C_k=(1+o(1))kE.                         \tag{1}
$$
With $O_\epsilon(n/E)$ permutations one can obtain $2^{(1-\epsilon)n}$ joint values whenever $E\ge C_\epsilon\ln(n+1)$. A single ordered schedule per width works simultaneously for all primes $2^n\le p<2^{n+1}$ and their multipliers, using the first $O_\epsilon(n/E)$ permutations of the schedule at a mark with entropy $E$. These statements apply to the full fair word without any side observations.

## A signed Hamming distance estimate at the original mark

Write $r,l$ for the counts of $+1,-1$ in a signed difference. Let $q_{r,l}$ be the fraction of all arrangements of this multiset (and $n-r-l$ zeros) that return to zero at $y$. Put $u=(r+l)/n$, $v=(r-l)/n$ and
$$
 \rho=\max\{|1-2u|,\ 1-2u+2v^2\},\qquad A=(1-\rho)/(1+\rho).
$$
Then $0\le\rho\le1$ and
$$
                 q_{r,l}\le \min\{1,(n+1)^2e^{-AE}\}.                 \tag{2}
$$
The same bound holds for the probability of any prescribed target of the signed sum. This estimate compares a single conditional count, including imbalanced signs, to the original fair collision probability.

Use independent signed coefficients with probabilities $r/n,l/n,1-u$. The probability of the specified counts is at least $(n+1)^{-2}$. Indeed the total number of nonzeros has a binomial law with mean $r+l$, and conditional on that count the positive number has a binomial law with mean $r$. Each specified mean is a mode. The one-site characteristic function at angle $\theta$ has modulus squared
$$
 (1-2u z)^2+4v^2 z(1-z),\qquad z=\sin^2(\theta/2).
$$
It is at most $[1-(1-\rho)z]^2$. After subtracting the squared modulus and dividing by $z$, the difference is linear in $z$. Its values at $0,1$ are nonnegative by $\rho\ge1-2u+2v^2$ and $\rho\ge|1-2u|$ respectively. The inequality at $z=0$ before division is equality.

Fourier inversion bounds any point probability by the character average of the products of these nonnegative majorants. That average is exactly the probability of equal endpoint for a fair cube word and its $\rho$-correlated copy (each bit is independently retained with probability $\rho$ and resampled otherwise). For the fiber of mass $a_s=\Pr(Y=s)$ the Boolean small-set expansion inequality bounds the probability of both words lying there by $a_s^{2/(1+\rho)}$. Summing and using $\sum_s a_s=1$, $\sum_s a_s^2=e^{-E}$ gives
$$
        \sum_s a_s^{2/(1+\rho)}\le (\sum_s a_s^2)^{(1-\rho)/(1+\rho)}.
$$
Dividing by the count probability proves (2). The small-set inequality follows by applying hypercontractivity to the squared $L^2$ norm of $T_{\sqrt\rho}1_{Y=s}$. [O'Donnell, Analysis of Boolean Functions, Small-Set Expansion Theorem](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=264)

## Independent tests at the same scalar cost

Let $M_{r,l}$ be the multinomial probability of counts $r,l,n-r-l$ under $(1/4,1/4,1/2)$. Conditional on these counts, independent permutations give independent uniform arrangements. Thus
$$
  \mathbb E_\pi C_k=\sum_{r,l}M_{r,l}q_{r,l}^k\ge
                  (\sum_{r,l}M_{r,l}q_{r,l})^k=e^{-kE}.                \tag{3}
$$
One can set the first permutation to the identity throughout, by precomposing all readings by its inverse. In that case the probability that an ordinary collision survives the other tests, averaged over the schedules, is exactly $e^E\mathbb E_\pi C_k$.

For $kE=o(n)$ take $s=3\sqrt{kE/n}$. Except with probability $O(\exp[-(9/2)kE])$, $|u-1/2|\le s$ and $|v|\le s$, by Hoeffding's inequality on the two sums of independent bounded variables. On these counts $\rho\le2s+2s^2$, so (2) gives
$$
   q_{r,l}^k\le \exp[-kE+O(kEs+k\ln(n+1))].
$$
Together with (3) this proves (1). In particular, with probability tending to one the original collision survives the second uniformly permuted reading with probability at most $\exp[-(1-o(1))E]$ when $E=o(n)$ and $E/\ln(n+1)\to\infty$. This comparison puts both readings at the original width. Its cost in the single support bound is the power $k$, since all joint values lie in $S_n(y)^k$.

## A uniform schedule approaching the whole cube

Fix $0<\epsilon<1$. Choose $0<\delta<1/2$ so the binary entropy of $\delta$ is below $\epsilon\ln2/8$. The probability that $u$ is outside $[\delta,1-\delta]$ is at most $2\exp[-n(\ln2-h(\delta))]$ by the binomial bound. On the remaining counts $|v|\le u$ and $\rho\le1-2u(1-u)\le1-2\delta(1-\delta)$. Consequently $A\ge a_\delta>0$. If $E\ge(4/a_\delta)\ln(n+1)$, (2) gives $q_{r,l}\le e^{-a_\delta E/2}$. Taking $k_0=\lceil (2\ln2/a_\delta)n/E\rceil$ makes $\mathbb E C_{k_0}\le 2^{-(1-\epsilon/4)n}$ for sufficiently large $n$. In a single batch the probability that $C_{k_0}>2^{-(1-\epsilon)n}$ is at most $2^{-3\epsilon n/4}$.

Choose an ordered list of independent uniform permutations. For each mark take the first $B k_0$ readings, in $B=\lceil 5/\epsilon\rceil$ independent batches. Failure of the full prefix implies all batches fail; there are fewer than $2^{2n+2}$ prime/multiplier pairs to test. The union bound proves existence of a single successful list for every sufficiently large $n$, even though the prefix length depends on each mark. The failure probabilities after the union bound are summable in $n$, so independently drawing one list at each width works eventually with probability one. Readings after the longest required prefix may be omitted. Relabel the input sites to make the first reading the ordinary one.

On the central goal's high-order marks, $E\gg n(\ln\ln n/\ln n)^3$, so the longest prefix used is $O_\epsilon((\ln n/\ln\ln n)^3)$. A fixed prefix recovering $2^{\eta n}$ joint values for fixed $\eta>0$ on all eligible marks on density-one primes would imply the uniform single support bound immediately. Conversely under that bound the lexicographically first representative of every endpoint gives a family with VC dimension $\ge c n$ by Sauer–Shelah. Its shattered sites are binary dissociated, since replacing the larger of two equivalent local patterns contradicts lexicographic minimality. Conditioning on the remaining bits gives $E\ge cn\ln2$ and the schedule then uses a fixed prefix. The uniform bound on that prefix length remains open. [Original collision lower bound](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md) · [Finite-field criterion, Theorem 4 and Lemma 5](https://arxiv.org/pdf/1810.13363#page=3)

## Permuting only inside power progressions

One may also divide the sites into their $d$ residue classes modulo $d$ and permute independently only within each class. This restricts every reordering to the same stride-$d$ lists of powers of $y^d$ already present in the original sum. Let $m_*=\lfloor n/d\rfloor$ and $m^*=\lceil n/d\rceil$. With $E=E_n(y)$, the asymptotic (1) remains valid provided
$$
      d\ln(m^*+1)=o(E),\qquad \ln(2d)+kE=o(m_*).
$$
To see this, condition on the signed counts separately in each class. The independent ternary count probabilities cost at most $(m^*+1)^{2d}$. If $\rho_j$ are the parameters from (2) for these classes, all Fourier factors are bounded using $\rho=\max_j\rho_j$. The resulting small-set estimate still involves the ordinary endpoint $Y$ and its original $E$. Use $s=3\sqrt{(kE+\ln(2d))/m_*}$ and the union bound over the classwise Hoeffding estimates. The conditional return probabilities are independent across the $k$ reorders once all the class counts are fixed, giving the same moment identity and Jensen lower bound as in (3). The stride-specific error terms now tend to zero on the scale $kE$. In particular even permuting bits just within each fixed stride class simultaneously makes a second test detect all but $\exp[-(1-o(1))E]$ of the ordinary collisions on average in the sublinear regime.

## Exact reconstruction without exceptional words

At an individual mark with $\operatorname{ord}_p(y)>n$ and $E\ge \ln(n+1)$, there exists a list of
$$
      O\!\left(\frac{n}{E}\left[1+\ln(2+E/\ln(n+1))\right]\right)       \tag{4}
$$
ordinary permutations distinguishing **every** binary word. This statement allows a different list at each mark.

For a nonconstant signed difference let $t=n-\max(r,l,n-r-l)$. Condition on the locations of all minority entries except one. Its last location is uniform on at least $n-t+1$ sites, and the scalar sum changes by a nonzero multiple of the distinct site powers as that location changes. Thus $q_{r,l}\le3/n$. There is also the bound $q_{r,l}\le(n+1)^2\exp[-tE/(6n)]$. For this use the two largest category probabilities $a,b$, with $a\ge1/3$ and $b\ge t/(2n)$. If their digit values differ by $h\in\{1,2\}$, the squared one-site characteristic modulus is at most $1-4ab\sin^2(h\theta/2)$ by its exact pairwise-difference expansion. Its square root is at most $1-2ab\sin^2(h\theta/2)$. Multiplication of the Fourier frequency by $h$ permutes the field, so the small-set proof of (2) applies with $\rho=1-2ab$. The noise exponent is $ab/(1-ab)\ge t/(6n)$.

Combining the bounds gives $-\ln q_{r,l}\ge c(\ln(n+1)+tE/n)$ for all sufficiently large $n$, with an absolute constant: use $3/n$ until $tE/n\ge 24\ln(n+1)$ and the exponential bound afterwards. There are at most $3\binom nt2^t$ signed differences with this minority count. The two nonzero constant differences never return when $\operatorname{ord}_p(y)>n$. Since
$$
 t\ln(2en/t)\ll (\ln(n+1)+tE/n)\,
       (n/E)[1+\ln(2+E/\ln(n+1))],
$$
the expected number of nonzero signed differences that survive all the permutations in (4) is smaller than one on choosing the absolute multiple large enough. The displayed inequality follows by splitting at $t=n\ln(n+1)/E$ and using monotonicity of $t\ln(2en/t)$ below that point. This proves (4).

## An explicit transfer of the separate stride readings

For $1\le d\le n$ let $X_j=\sum_{i\equiv j\bmod d}w_i y^i$, $m_j$ be the number of indices in that class, and $b_j$ its last bit. Assume $\operatorname{ord}_p(y)>n$. Compare the ordinary endpoint $Y$ with the one obtained by rotating just this class forward one site. The latter minus $Y$ is
$$
            (y^d-1)X_j+(1-y^{dm_j})y^j b_j.
$$
When the first $d$ sites are binary dissociated, the $d+1$ ordinary readings consisting of $Y$, a cyclic rotation of the whole original tape forward by $d$, and individual rotations of $d-1$ classes recover every $X_j$. Indeed, subtract $y^dY$ from the whole-tape reading and divide by $1-y^n$ to recover the endpoint of the last $d$ consecutive bits after moving them to the first $d$ sites. These are exactly the $d$ boundary bits $b_j$, so the individual rotations determine $d-1$ class values. Subtract these from $Y$ for the last one. For any family of strides with maximum $d$ below this injectivity threshold, the same whole-tape rotation supplies every required boundary bit. Thus $2+\sum_q(q-1)$ ordinary permutations recover the complete class-vector observation for the selected strides $q$. Each individual reading has the original endpoint distribution.

Even if the first $d$ sites have a collision, $2d$ ordinary readings suffice for a single stride. Include $Y$ and the $d$ one-class rotations. Use $d-1$ transpositions connecting all boundary bits in a tree. Each transposition compared with $Y$ gives the signed difference of the corresponding bits, since the two distinct powers have nonzero difference. These differences fix the full boundary pattern unless it is constant. In that case the class values given by the rotations change, between the two alternatives, by the full sums of their own sites. Their total changes by $(y^n-1)/(y-1)\ne0$, so $Y$ resolves the two alternatives. These are scalar tests directly in the original prime group. They permit using the [separate-stride fiber estimates](when-several-small-strides-together-recover-the-original-binary-word.md) with every test evaluated at the same multiplier.

When $n=dm$ there is a more efficient list without any prefix condition. In each consecutive row of $d$ sites cyclically permute its residues by the same offset $s$. With $Z_j=\sum_{t<m}w_{dt+j}(y^d)^t$ the $d$ ordinary outputs are
$$
          T_s=\sum_{j<d} y^{(j+s)\bmod d} Z_j,\qquad
          T_{s+1}-yT_s=(1-y^d)Z_{d-1-s},
$$
where $s$ in the output index is cyclic modulo $d$. These $d$ scalar outputs give the exact vector $(Z_j)$ whenever $y^d\ne1$. For uneven rows one can handle the shorter part separately as above. At a real expanding source the following simultaneous construction pays no extra query for the shorter part.

## The optimal number of ordinary reorderings at every fixed Salem number

For every fixed Salem number $1<\beta<2$, the minimum number of permutations of the original power sites sufficient for recovering **every word** at all sufficiently large widths is exactly
$$
                         K=\left\lceil\frac{\ln2}{\ln\beta}\right\rceil.       \tag{5}
$$
The same number is optimal at all sufficiently large prime reductions at the original width $n=\lfloor\log_2p\rfloor$, in particular among the eligible reductions. The construction for a given $K,n$ is independent of the number, its degree, and the reducing prime. It works over the reals for **any** $\beta>1$ with $\beta^K\ge2$. The lower bound uses the Salem upper count. No comparison between $K$ and the degree is required.

Write $n=Km+r$ with $0\le r<K$. Partition the suffix starting at site $r$ into $m$ consecutive rows of length $K$. Set $z=\beta^K$, $Z_j=\sum_{t<m}w_{r+Kt+j}z^t$. Rotate residues by $s$ within every row for the $s$th query. The first $r$ sites remain within the prefix. In the cyclic sequence of $K$ layouts rotate the prefix forward by one on the first $r$ transitions, and keep its ordering on the remaining $K-r$ transitions. After the $K$th transition the entire layout has returned to the initial one. Write $P_s$ for the ordinary real reading of the prefix in this layout, taking $P_s=0$ for $r=0$. Then
$$
 T_{s+1}-\beta T_s=\beta^r(1-z) Z_{K-1-s}+P_{s+1}-\beta P_s.             \tag{6}
$$
The prefix correction always belongs to $[1-\beta^r,0]$. On a moving step it equals $(1-\beta^r)$ times the bit crossing the end of the prefix, and on a fixed step it equals $(1-\beta)P_s$. After normalization by $\beta^r(1-z)$ this interval has length $(1-\beta^{-r})/(z-1)<1$.

The $z$-base binary sums are at least one apart. In a difference with largest occupied index $t$, domination gives $z^t-\sum_{j<t}z^j\ge1$ for real $z\ge2$. Equation (6) therefore identifies every $Z_j$ exactly, even if the prefix has internal collisions. Each identified sum gives its unique binary lane. Subtract its contribution on the $r$ moving transitions in (6) to recover the $r$ prefix bits in turn. This works even when $n<K$.

A fixed Salem number satisfies $|S_n(\beta)|\le C_\beta n^{D-2}\beta^n$ where $D$ is its degree, by counting lattice points in the box of all embeddings. The side lengths are $O_\beta(\beta^n)$ at the expanding place, $O_\beta(1)$ at the contracting place and $O(n)$ at the neutral places. Since $\beta^{K-1}<2$, at most $|S_n(\beta)|^{K-1}<2^n$ possible tuples exist with $K-1$ scalar queries for sufficiently large $n$. This proves optimality, even if the permutations are chosen successively from earlier answers. At a reducing prime and the prescribed width, a nonzero signed native evaluation has norm at most $n^D\beta^{n-1}<p$ eventually, so every ordinary equality lifts. Equal tuples of modular queries then give equal tuples over the reals, while the modular support is always bounded by the native support. These give both directions of (5). For a fixed Salem source there are infinitely many eligible reductions: completely splitting primes have positive density, and small-order marks $\le (2X)^{1/3}$ at $X<p\le2X$ occur only at divisors of the product of the nonzero norms of $\beta^i-1$ through that index. Its logarithm is $O_\beta(X^{2/3})$. [Native upper bound](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-uniform-count-for-binary-sums-at-every-width-of-a-small-salem-number.md)

For Lehmer's Salem number, $\beta^4<2<\beta^5$, so (5) gives precisely **five**. A uniform bound for the same optimal query count across all fixed Salem sources would give a positive Salem gap. The general prime-group problem still includes all eligible multipliers.

The estimate has a moving-degree version. Write $H=\ln\beta$ and let $K_{p,y,n}$ be the least number of ordinary permutations that recover every word at the given mark. Whenever $n^D\beta^{n-1}<p$ one has
$$
 \frac{n\ln2}{nH+(D-2)\ln n+O(D+\ln^+(1/H))}
                 \ \le\ K_{p,y,n}\ \le\ \lceil\ln2/H\rceil,               \tag{7}
$$
with an absolute constant in the denominator, for $1<\beta<2$. The degree-uniform upper bound on the number of native endpoints needed here follows directly by covering the two real intervals and the $D-2$ real dimensions from the neutral conjugates by cubes of side $1/2$. Two algebraic integers in the same cube would differ by an algebraic integer of norm strictly below one in modulus, hence would agree. The real intervals have lengths at most $\beta^n/(\beta-1)$ and $1/(1-\beta^{-1})$; each neutral dimension lies in $[-n,n]$. Counting cubes yields the stated denominator. In particular, if $H\to0$ and $D\ln n=o(nH)$ at original logarithmic widths, then the norm condition holds eventually and $K_{p,y,n}\sim\ln2/H$ along that moving family. No existence of a sequence of Salem numbers tending to one is assumed.

## Exact finite checks

Enumeration of the signed counts and their returns checked (2) for 500 choices of $p,y,n$, including every nonzero $y$ for $p=5,7,11,13,17,23,31$ and $2\le n\le6$. At widths up to four all permutations were enumerated to verify the two-test identity (3) directly at all these primes and $y\ne1$.

At $p=1031$, $y=10$ has order 103 and the ordinary width is ten. There are 625 different endpoints for the 1024 words, with fair collision probability $1083/524288$. Add one independent uniform permutation. The mean joint collision probability is exactly $90553/91750400$, and the expected number of surviving nonzero signed differences is $913/3150$. Each difference and its negative occur together. Therefore the fraction of second permutations that recover every bit is at least $1-913/6300$. The explicit substitution of the site address $i\mapsto 3i\bmod 10$, together with the ordinary reading, distinguishes all 1024 words. Evaluating the two pure-permutation outputs requires no powers outside the original interval.

Both explicit separate-class decoders were also enumerated on all binary words at small marks: the $2d$-reading version passed at 1,210 parameters and the $d+1$-reading version at all 810 of them meeting its extra dissociation assumption.

At the Lehmer root $y=73305401628558440997814828$ modulo $2^{89}-1$, the five fixed layouts in (5) separated all $2^n$ inputs at each width $1\le n\le15$. Ordinary collisions occur from width eleven. The cyclic recurrence and the prefix crossing bit in (6) were checked by exact modular arithmetic for every input at these widths and for 300 words at each width from 84 through the original width 88, covering every remainder modulo five. [Prime and native checks for this reduction](how-forward-and-reversed-integer-readings-bound-the-original-binary-collisions.md)

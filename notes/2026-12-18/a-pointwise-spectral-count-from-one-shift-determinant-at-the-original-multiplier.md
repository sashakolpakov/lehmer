# A pointwise spectral count from one shift determinant at the original multiplier

Take an odd prime $p$, put $n=\lceil\log_2 p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $`\|y\|`$ for distance to the nearest integer. At an integer width $L\ge n$ and radius $0<\delta\le1/2$ count
~~~math
       N_L(\delta)=\#\left\{\xi\in\mathbb F_p:
                   \sum_{j=0}^{L-1}\|\xi x^j/p\|^2\le\delta^2\right\}.
~~~
The zero frequency is included. For an integer polynomial $Q$ let $T_Q(a)$ be the Euclidean volume of the coefficient vectors of its first $a$ consecutive shifts, starting at $Q$, with $T_Q(0)=1$.

**Theorem.** Let $Q$ run over primitive integer polynomials of degree $1\le d\le L$ with $Q(0)\ne0$ and $Q(x)=0\bmod p$. Define
~~~math
 \begin{aligned}
        U&=\ln(\sqrt n/\delta),
        \\ C&=\min\left\{\ln p,\ \min_Q
                    \left(\ln T_Q(L-d)+d\ln(\sqrt d/\delta)\right)\right\}.
 \end{aligned}
~~~
Uniformly at every sufficiently large prime, for $n\le L\le n^{10}$,
~~~math
                 \ln\frac p{N_L(\delta)}=C+O(C/U).                     \tag{1}
~~~
The constants are absolute. The same holds for any fixed polynomial upper bound on $L$ with the starting prime allowed to depend on the exponent. The estimate has relative error tending to zero even when the cost $C$ is sublinear in $n$. There is no bound on the coefficient lengths of the polynomials. A minimizing score below $\ln p$ is attained, since for each fixed degree the squared volumes are positive integers.

At a reduction of a known monic irreducible unit polynomial $P$ with degree $d\le n$, $P(x)=0\bmod p$ and $H=\ln M(P)\le\ln2$, the simpler law is
~~~math
    \ln N_L(\delta)=\left[\ln p-LH-d\ln(1/\delta)\right]_+
                   +O\big(d\ln(2L)+(\ln p)/U\big).                    \tag{2}
~~~
Here $[v]_+=\max(0,v)$. If $d\ln n=o(n)$ and $\ln(1/\delta)\ge 2H$, then for any fixed $\epsilon>0$,
~~~math
               LH+d\ln(1/\delta)\ge(1+\epsilon)\ln p
                           \quad\Longrightarrow\quad N_L(\delta)=1     \tag{3}
~~~
eventually. The precision hypothesis is automatic for $H\le(\ln2)/2$. Thus a growing degree can give the entire profile in length and precision. We give the corresponding statement about individual phases and the fair binary walk below.

The [exponential tolerance calculation](../2026-12-13/the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md) treats a fixed precision exponent, where a bounded-degree recurrence can be recovered. The [critical degree estimate](../2026-12-16/the-critical-degree-for-near-maximal-power-sums-and-ordinary-binary-growth.md) allows a varying degree with a bounded coefficient length. Here we apply the Gaussian estimate to the full phase lattice in two steps. The second step costs only a constant times the dimension still present at the intermediate scale. The [consecutive shift argument](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) then gives a single polynomial at the same prime and multiplier.

## The size of the parameters

Put $a=\ln(1/\delta)$. We may suppose $a\le\ln p$, since otherwise $\xi=0$ is forced by the first coordinate and $C=\ln p$. For a nonzero integral $Q$, write $H(Q)=\ln M(Q)\ge0$. We use
~~~math
        \ln T_Q(j)\ge jH(Q),\qquad
        \ln T_Q(j+b)\le(1+b/j)\ln T_Q(j)\quad(j\ge1,\ b\ge0).          \tag{4}
~~~
The successive orthogonalized lengths are the minimal coefficient norms of $Q$ times a real monic polynomial of successive degrees. They are at least $M(Q)$ by Jensen and Parseval, and decrease weakly by shifting the previous candidate.

We first record
~~~math
                C\gg n/(\ln n)^3,\qquad
                d\ll C/U\quad\text{for any polynomial attaining }C.    \tag{5}
~~~
For the first inequality any degree at least $L/2$ suffices immediately. Otherwise take an irreducible factor marked by $x$ modulo $p$. If noncyclotomic it has log measure $\gg 1/(\ln n)^3$, by [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401) and bounded-degree finiteness for units, and by the leading or constant coefficient for nonunits. Apply (4) with $L-d\ge L/2$. If cyclotomic of conductor $m$, then $`\mathop{\mathrm{ord}}_p(x)\mid m`$, so $m\ge n$ and $d\ge\varphi(m)\gg n/\ln n$. Indeed
~~~math
     \frac m{\varphi(m)}
          =\prod_{q\mid m,\ q\ {\rm prime}}\frac{1+1/q}{1-1/q^2}
          \le \zeta(2)\sum_{j\mid m}1/j\le2(1+\ln m).
~~~
Now use the degree term. For the second assertion of (5), either $a\ge\ln n$ or $d\ge\sqrt n$ gives $\ln(\sqrt d/\delta)\gg U$ directly. In the remaining case use the first assertion.

Define
~~~math
                 b=\max(1,C/U),\qquad t=\ln(\sqrt b/\delta).
~~~
We have $b\asymp C/U$, since $C\ge\min(a,\ln p)$ and (5) covers small $a$. Also $t\asymp U$ and $e^t\gg\sqrt n/(\ln n)^2$. Indeed for $a\ge\ln n$ use $t\ge a$, and otherwise $b\gg n/(\ln n)^4$ by (5).

## The objective on integer relations

Write $`\Lambda_w=\{v\in\mathbb Z^w:\sum_{i<w}v_i x^i=0\bmod p\}`$, with indices starting at zero. For $v>0$ put
~~~math
        B_w(v)=\min_{M\subseteq\Lambda_w}
                 ((w-\mathop{\mathrm{rank}} M)v+\ln\det M),
~~~
using covolume in the span, including $\det 0=1$. The entire kernel costs $\ln p$. At any width a polynomial $Q$ of the indicated kind supplies its $w-d$ shifts when $d\le w$. Consequently
~~~math
                       B_L(t)\le C+O(b),
~~~
since $d\ln(b/d)\le b/e$.

For the reverse bound, $B_w(v)$ is increasing weakly in $w$ by deleting the last coordinate of a minimizing lattice. A rank-one loss has orthogonal quotient length at least one by integrality. We use the following more general implication. If $B=B_L(v)<\ln p$ and $B/v<L/2$, there exist an integer $w$ with $L-\lfloor B/v\rfloor\le w<L$ and a polynomial $Q$ as above with
~~~math
                  1\le L-w\le d\le B/v,\qquad
                  d v+\ln T_Q(w-d)\le B.                              \tag{6}
~~~
Indeed at each of these widths including $L$, choose a minimizing lattice of greatest rank. Its codimension lies in $[1,\lfloor B/v\rfloor]$. The two zero paddings of each chosen lattice are contained in the next one, by comparing sums and intersections at the two widths and using primitivity in the kernel. Thus the codimension decreases weakly, since the two shifts of a nonzero span increase its dimension by at least one. At some pair $w,w+1$ the codimensions agree. Choose the last such pair, with common codimension $d$. Each step beyond $w+1$ strictly decreases the codimension and it ends at least one, so $L-w\le d$. The [consecutive shift lemma and saturation argument](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) identify the chosen lattice at $w$ with the shifts of a primitive polynomial of degree equal to that codimension. In particular it has nonzero constant coefficient. Saturation in the ambient integer lattice follows because the index in the saturation divides $p$ and the determinant is less than $p$. This proves (6).

Apply (6) at $v=t$ when $B_L(t)<\ln p$. Here $B_L(t)/t=O(b)=o(L)$ and $w-d\ge L/2$. Extending the shifts by $L-w$ in (4) costs $O(bB_L(t)/L)=O(b)$. Replacing $d t$ by $d\ln(\sqrt d/\delta)$ costs at most $O(b)$ since $d\ll b$. We have proved
~~~math
                         B_L(t)=C+O(b).                                \tag{7}
~~~

## A Gaussian estimate using the intermediate codimension

The dual of $\Lambda=\Lambda_L$ is
~~~math
        \Gamma=\mathbb Z^L+\frac1p(1,x,\ldots,x^{L-1})\mathbb Z ,
        \qquad\det\Gamma=1/p .
~~~
In this formula use any integer representatives of the powers. In the ball of Euclidean radius $\delta$ each point gives a different frequency and the count is $N_L(\delta)$, since $p$ is odd. For $s=e^{-t}$ we have
~~~math
      \min_{E\subseteq\Gamma}\ln\left(\det E/s^{\mathop{\mathrm{rank}}E}\right)
                           =B_L(t)-\ln p.                              \tag{8}
~~~
Indeed restrict to primitive lattices on both sides. If $M\subseteq\Lambda$ has codimension $r$, then $\Gamma\cap M^\perp$ is the dual of the projection of $\Lambda$ off $M$. It has rank $r$ and determinant $\det M/p$. Orthogonal complementation gives a bijection of the primitive sublattices.

Write $`\rho_s(J)=\sum_{y\in J}\exp(-\pi\|y\|_2^2/s^2)`$. Call a lattice weakly stable if every sublattice has determinant at least one. We use [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19), in the span of a weakly stable lattice $J$ of rank $r$,
~~~math
                    \rho_s(J)\le(1-e^{-1/(2es^2)})^{-r}.               \tag{9}
~~~
For a primitive sublattice $A$ of any lattice $D$, writing $D/A$ for its orthogonal quotient, we have $\rho_s(D)\le\rho_s(A)\rho_s(D/A)$ by summing over cosets. Poisson summation bounds the mass in each translate by the centered mass.

For an arbitrary rank-$`r`$ lattice $D$, choose $A$ minimizing $`\det A/s^{\mathop{\mathrm{rank}} A}`$ inside $D$. Then $(D/A)/s$ and $`s A^*`$ are weakly stable. The first assertion follows by lifting a projected lattice and adjoining $A$. For the second, every orthogonal quotient of $A$ of rank $j$ has determinant at most $s^j$ by comparison with its kernel. Its dual has determinant at least $s^{-j}$, and these duals account for the primitive sublattices of $`A^*`$. Using (9) at scale one and Poisson summation on $A$ gives an absolute $C_0$ with
~~~math
          \rho_s(D)\le C_0^r
                \left(\min_{A\subseteq D}\det A/s^{\mathop{\mathrm{rank}} A}\right)^{-1}.
                                                                         \tag{10}
~~~

We need (10) only in dimension $O(b)$. Choose $M$ attaining $B_L(t/2)$ and put $D=\Gamma\cap M^\perp$. Its rank is at most $2B_L(t/2)/t\le2B_L(t)/t=O(b)$. The projection of $\Gamma$ off $D$ is $`M^*`$ by primitivity. The lattice $`e^{t/2}M^*`$ is weakly stable by the same quotient argument applied to $M$ at threshold $t/2$. Thus
~~~math
                  \ln\rho_s(M^*)\le -L\ln(1-e^{-e^t/(2e)})=o(1)
~~~
by the lower bound for $e^t$ and the polynomial width. Now (8) bounds the minimum in (10) from below, and $\delta^2/s^2=b$. Hence
~~~math
        \ln N_L(\delta)\le\pi b+\ln\rho_s(D)+\ln\rho_s(M^*)
                    \le \ln p-B_L(t)+O(b).                             \tag{11}
~~~

For the lower bound take $E$ attaining (8), of rank $r\le B_L(t)/t=O(b)$ by duality and integrality on the primal side. In its span a ball of radius $\delta/2$ has a translate containing at least its volume divided by $\det E$ lattice points, by averaging over one cell. Subtract one point from all the others, keeping zero too. For $r>0$ use the inscribed cube of side $\delta/\sqrt r$ to obtain
~~~math
       \ln N_L(\delta)\ge\ln p-B_L(t)+\frac r2\ln(b/r)
                         \ge\ln p-B_L(t)-O(b).
~~~
At rank zero the same bound follows from the zero frequency. Together with (7) and (11) this proves (1).

## One marked unit polynomial

Suppose $P$ is as in (2). For $r\ge1$ the [power basis Gram determinant bound (2)](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) gives
~~~math
           \ln T_P(r)\le(r+d-1)H+\tfrac d2\ln(r+d).
~~~
The estimate also holds at $r=0$. If a primitive integer $Q$ of degree $r$ vanishes at $x$ and is coprime to $P$, its nonzero resultant with $P$ is divisible by $p$. The Sylvester determinant and the product bound on joint volume give
~~~math
        \ln p\le \ln T_P(r)+\ln T_Q(d)
                 \le \ln T_Q(d)+rH+O(d\ln(2L))\qquad(r\le L).          \tag{12}
~~~
No assumptions on the coefficient sizes or multiplicities of $Q$ enter here.

If $d>L/3$, (2) follows from the trivial bounds on the count. Otherwise $P$ itself gives
~~~math
                C\le\min\{\ln p,LH+da\}+O(d\ln(2L)).
~~~
For the opposite inequality assume $C<\ln p$ and take a polynomial $Q$ attaining it, of degree $r=O(n/\ln n)$ by (5). If $P$ divides $Q$, use (4), $r\ge d$ and $a\ge\ln2\ge H$ to get
~~~math
                  C\ge (L-r)H+ra\ge LH+da-dH .
~~~
Otherwise apply (12), since $d\le L-r$, and use monotonicity of $\ln T_Q$ to get $C\ge\ln p-O(d\ln(2L))$. This proves (2) by (1).

For (3) we may suppose $a\le\ln p$. Take $\eta=\min(1,\epsilon)/100$, $v=a-\eta\ln2\ge(1-\eta)a$, and assume there is a nonzero frequency in the ball. Its centered lift generates a line of covolume at most $\delta$. Equation (8) at threshold $v$ thus gives $B=B_L(v)<\ln p$. We have
~~~math
                         B/v\le(1/2-\eta)L.
~~~
Indeed if $a\ge4\ln2$, use $L\ge n$. Otherwise $da=o(n)$ and the hypothesis gives $LH\ge(1+\epsilon/2)\ln p$ eventually. Since $2H\le a$, the claim follows from $2(1-\eta)(1+\epsilon/2)\ge 2/(1-2\eta)$.

Take the last equality of codimensions in (6). We obtain a primitive marked polynomial $Q$ of degree $r$ with
~~~math
            rv+\ln T_Q(w-r)<\ln p,\qquad L-w\le r,\qquad
                           w-r\ge 2\eta L\ge 2d .
~~~
If $P$ divides $Q$, use $r\ge d$ and $a\ge2H$ to get
~~~math
 \begin{aligned}
    rv+\ln T_Q(w-r)&\ge LH+r(a-2H)-\eta r\ln2
        \\ &\ge LH+da-2dH-2\eta\ln p>\ln p
 \end{aligned}
~~~
eventually, a contradiction.

Otherwise apply the Sylvester argument to $P^2,Q$. Since $2d\le w-r$, monotonicity gives
~~~math
          2\ln p\le \ln T_{P^2}(r)+\ln T_Q(2d)
                     <\ln T_{P^2}(r)+\ln p-rv .
~~~
With $m=r+2d=O(n)$ we have
~~~math
                 \ln T_{P^2}(r)\le 2(m-1)H+2d\ln m=2rH+o(n).
~~~
Indeed form the $2d$ by $m$ matrix $E$ evaluating a polynomial and its first derivative at every root of $P$. Its kernel is spanned by the $r$ shifts of $P^2$. The first $2d$ columns have determinant of modulus $|\mathrm{disc}(P)|^2$ by the confluent Vandermonde formula, obtained by taking difference quotients in pairs of ordinary Vandermonde rows. The shifts have complementary minor one by monicity. Thus complementary minors and Cauchy–Binet give
~~~math
              T_{P^2}(r)=\sqrt{\det(EE^*)}/|\mathrm{disc}(P)|^2.
~~~
At each root $z$ the two row norms are bounded by $\sqrt m$ and $m^{3/2}$ times $\max(1,|z|)^{m-1}$ respectively. Hadamard's inequality gives the claimed estimate. Therefore
~~~math
                \ln p\lt r(2H-v)+o(n)\le2\eta\ln p+o(n),
~~~
which is impossible. This proves (3).

## Consequences for the ordinary spectrum

The squared modulus of the Fourier coefficient of the ordinary length-$`L`$ binary sum is
~~~math
              f_L(\xi)=\prod_{j=0}^{L-1}\cos^2(\pi\xi x^j/p).
~~~
The count of $\xi$ with $f_L(\xi)\ge e^{-\delta^2}$ obeys the same (1). Indeed it lies between $N_L(\delta/5)$ and $N_L(\delta/2)$, since $-\ln\cos^2(\pi v)\ge\pi^2 v^2$ for $|v|\le1/2$, and $-\ln\cos^2(\pi v)\le25v^2$ for $|v|\le1/10$. Replacing $\delta$ by $\delta/5$ raises the score by at most $O(C/U)$ by testing the same polynomial and using (5). If $C=\ln p$ the score stays there.

Likewise the count with
~~~math
               \left|\sum_{j=0}^{L-1}\exp(2\pi i\xi x^j/p)\right|
                                          \ge L-\delta^2
~~~
lies between $N_L(\delta/5)$ and $N_{L-1}(\delta/2)$ when $x\ne1$. For the lower bound take real parts. For the upper bound the squared chord distances to a common unit complex number sum to at most $2\delta^2$. Between consecutive phases the squared chord distances sum to at most $8\delta^2$, and each is at most $4\delta^2\le1$ by the triangle inequality and Cauchy–Schwarz. A chord this short has turn $|v|\le1/6$, hence length $2\sin(\pi|v|)\ge6|v|$ by concavity. Thus the squared turns for the frequency $(x-1)\xi$ on $L-1$ sites sum to at most $8\delta^2/36<\delta^2/4$. The count therefore satisfies (1) for $L\ge n+1$ with the same $C$, since (4) bounds the increase of the minimizing cost in the last step by $O(C/L)$. More explicitly if the shorter cost is below $\ln p$, use its minimizing polynomial, of degree $O(n/\ln n)$, as a candidate at $L$. At $L=n$ the same conclusion holds by applying the proof of (1) also at $L=n-1$. Every use there of the lower bound $L\ge n$ requires only $L\ge n/2$.

For both Fourier counts the conclusion of (3) therefore holds throughout $H\le\ln2$ without the restriction $a\ge2H$. Indeed $\ln(2/\delta)\ge2\ln2$, and the change from $L$ to $L-1$ costs at most $\ln2$ in the hypothesis, absorbed by halving $\epsilon$. At the endpoint $L=n$ the same proof of (3) applies at $L=n-1$, since in the case $a\ge4\ln2$ the bound $B/v\le(1/2-\eta)(n-1)$ still holds for large $n$.

For the individual phase constraints write
~~~math
          B_L^\infty(\delta)=\#\{\xi:\max_{j\lt L}\|\xi x^j/p\|\le\delta\}.
~~~
At the reductions of (2), if $a/\ln n\to\infty$, both (2) and (3) hold for $B_L^\infty(\delta)$ as well. Use the inclusions between $N_L(\delta)$ and $N_L(\sqrt L\delta)$, since the change in $da$ is $O(d\ln(2L))$.

In particular take any sequence of these reductions with $d\ln n=o(n)$ and consider widths satisfying $n\le L\le n^{10}$. If
~~~math
       \frac{LH}{\ln p}\to T,\qquad
              \delta=p^{-s/d},\qquad s>0\ \text{fixed},
~~~
then **all four counts** satisfy
~~~math
                 \frac{\ln(\text{count})}{\ln p}\longrightarrow
                                         [1-T-s]_+.                    \tag{13}
~~~
For $T+s>1$ only the zero frequency remains eventually, by (3) and the stated comparisons. The law is pointwise at each reduction and allows varying polynomials.

If the infimum of log Mahler measures of nontorsion units is zero, take a sequence with $H\to0$ and for each choose arbitrarily large reducing primes with order at least $n$. Such primes exist for each fixed source by the [prime ideal and order argument](abel-derivative-ratios-of-the-prime-average-by-rank.md#the-uniform-exponential-rate-of-the-coefficients). Choose them so $d\ln n=o(n)$ and $H^{-1}=o(n)$. At the very same multipliers (13) then holds for every fixed $s>0$ and $T\ge0$, with $L=\max(n,\lfloor T\ln p/H\rfloor)$.

For the counts using the sum of squared turns, the squared Fourier modulus and the magnitude of the power sum, (13) also holds on this sequence at $s=0$ when $\delta$ is any fixed number in $(0,1/2]$. Equation (2) and the comparisons give the exponent. If $T>1$, (3) gives exact extinction of nonzero frequencies, also at $L-1$ since $L/n\to\infty$.

Thus failure of a gap would force the stated behavior even for simultaneous phase control over a growing multiple of the ordinary binary width. The argument does not exclude this behavior.

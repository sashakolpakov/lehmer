# The quadratic shift of the pressure transition at a real conjugate

The diagonal and expanding-root comparison functions for the log exponential moment at a Salem lift cross at

~~~math
                          g+g^2/4+O(g^3),
                 \qquad g=\ln M(\alpha).
~~~

We prove a uniform error $O_\epsilon(g^{3-\epsilon})$ in the log moment per site, for every fixed $0<\epsilon<1/4$. This distinguishes the two bounds on the scale $g^2$ around $g$. The error leaves the behavior within $O_\epsilon(g^{3-\epsilon})$ of the crossing unresolved. At the factorial crossing this gives a quantitative suppression estimate for disjoint lists, with a remaining error larger than the correction needed in the [integer test](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts).

## The estimates

Let $\alpha$ be a nontorsion algebraic unit with a positive real conjugate $\beta=e^g>1$, $g\to0$. On the character torus of the additive group $\mathbb Z[\alpha]$ put $y_j=\arg\chi(\alpha^j)$ and

~~~math
   F_m(t)=\mathbb E\exp\left(t\sum_{j=0}^{m-1}\cos y_j\right),\qquad
   I_0(t)=\frac1{2\pi}\int_0^{2\pi}e^{t\cos u}\,du .
~~~

**Theorem.** For all $m\ge1$ and $t\ge0$,

~~~math
 \boxed{\displaystyle
       \frac{\ln F_m(t)}m\le
              \max\{\ln I_0(t),t-g\}+O_\epsilon(g^{3-\epsilon}).}       \tag{1}
~~~

For a Salem number with expanding root $\beta$ this is an equality up to the stated error for the limiting pressure. The positive crossing of the two expressions is the unique $\tau$ with $\tau-\ln I_0(\tau)=g$. It has $\tau=g+g^2/4+O(g^3)$.

Two more estimates count returns $\sum_{j<m}c_j\alpha^j=0$ with integer digits. Give a digit $c$ weight $w_c$, multiply the weights and sum over returning words. Write $Z_m(w)$ for this sum. In both rows below $w_0=1$ and

~~~math
 \boxed{\begin{aligned}
        \ln Z_m(w)&\ll_\epsilon m g^{3-\epsilon},
   \\ w_{1}=w_{-1}&=(e^g-1)/2,\quad w_c=0\quad (|c|>1),
   \\ w_c&=z^{|c|}/|c|!,\qquad z=\ln((1+e^g)/2).
 \end{aligned}}                                                       \tag{2}
~~~

The second row of weights counts the factorial weights left after removing all opposite pairs. The first gives the signed series at the exact critical activity of the [binary lower bound (6)](../2026-12-19/the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit).

## A finite geometric sum estimate

Here and throughout the proof constants may depend on fixed exponents in the cutoffs. For fixed $A>1$ and $g^{-1/16}\le T\le g^{-A}$,

~~~math
             g\left|\sum_{j=0}^{l-1}e^{\mathrm i T e^{gj}}\right|
                   \ll_A g^{\delta_A}\qquad(0\le l\le 1/g)            \tag{3}
~~~

for some $\delta_A>0$. Indeed up to $T=g^{-15/16}$ the integral on $[0,gl]$ of $\exp(\mathrm i T e^u)$ is $O(1/T)$ by parts and the Riemann sum error is $O(gT)$. Enlarge the upper exponent by $1/2$ at each subsequent step. For $T\ge g^{-15/16}$ difference with shifts through $K=\lfloor g^{-1/4}\rfloor$. Explicitly, extend the summands by zero off the interval and apply Cauchy–Schwarz to the sum of their $K$ translates. Expanding the square shows that the square of the left side of (3) is at most

~~~math
 C\left(K^{-1}+K^{-1}\sum_{h=1}^{K-1}
      g\left|\sum_{j=0}^{l-h-1}
              e^{\mathrm i T(e^{gh}-1)e^{gj}}\right|\right).
~~~

For $h<g^{-3/16}$ the trivial bound costs $O(g^{1/16})$ in total. Otherwise the new frequency lies between $g^{-1/16}$ and $Tg^{1/2}$ for small $g$. Induction proves (3).

In particular for any $W(r)=1+2w_1\cos r+2w_2\cos(2r)$ with $0\le w_i\le Cg^i$, and for all $r\ge1$ and $k\ge0$ with $e^{gk}r\le g^{-A}$,

~~~math
               0<\prod_{j=0}^{k-1}W(e^{gj}r)\ll_A 1.              \tag{4}
~~~

In the logarithm the errors after the linear cosine sum cost $O(kg^2)=o(1)$. Up to argument $g^{-1/16}$, compare the mesh sum times $g$ with $`\int \cos u\,du/u`$ by total variation. This integral from one to any larger endpoint is bounded. For the remaining arguments partition into $O_A(\ln(1/g))$ intervals of length at most $1/g$ and use (3).

## Two nearly cancelling powers

Fix $B_0\ge6$ and $L=\lceil B_0\ln(1/g)/g\rceil$. For any $\eta>0$ we can fix a sufficiently large $A=A(\eta,B_0)$ such that, uniformly over real $x$ and signs $`\sigma,\rho\in\{1,-1\}`$, the number of pairs $1\le r,s\le L$ with

~~~math
         |x-\beta^{-r}(\sigma+\rho\beta^{-s})|
                       \le g^A\beta^{-r-s}                           \tag{5}
~~~

is $O_\eta(g^{-\eta})$. We include details because a uniform estimate for near equalities is important here.

Since $|1\pm e^{-gs}|\gg g$, a solution has $x\ne0$ and

~~~math
      |gr+\ln|x|-B(gs)|\ll g^{A-1},\qquad
                  B(u)=\ln(1\pm e^{-u}).
~~~

We may take $0<\eta<1$. Use intervals with left endpoint $u_0\ge g$ and length at most $b g^\theta$, where $b=\min(u_0,1)$ and $\theta=\eta/2$. Cover $[g,gL]$ by $O(g^{-\theta}\ln(1/g))$ such intervals by using a dyadic partition through one and a uniform partition beyond. On each interval the derivatives of $B(u_0+bv)$ of every fixed positive order are bounded uniformly for $0\le v\le g^\theta$. This follows directly for the plus sign and from $B(u)=\ln u+\ln((1-e^{-u})/u)$ near zero for the minus sign.

Take $D$ large in terms of $\theta$ and put $M=(D+1)(D+2)/2$. For any $M$ solutions on one interval form the determinant of all monomials of total degree at most $D$ evaluated at $(gs,gr)$. Translate both coordinates by constants, subtracting $u_0$ and $B(u_0)-\ln|x|$ respectively. This preserves the determinant by triangularity. Its absolute value is

~~~math
                      O_D(g^{\theta M(M-1)/2}+g^{A-1}).
~~~

Indeed replace the second translated coordinate by $B(gs)-B(u_0)$, with the displayed perturbation error since all entries are bounded. The resulting columns are values of smooth functions of $v$ with bounded derivatives through order $M-1$. Divided differences factor out the Vandermonde product of the $v$'s, bounded by $g^{\theta M(M-1)/2}$. Equal first coordinates give zero directly after replacement.

Before translation a nonzero determinant has magnitude at least $g^{DM}$ by integrality. Choose $D$ with $\theta(M-1)/2>D$, then $A>DM+2$. Thus all the solutions in the interval lie on one nonzero polynomial of degree at most $D$ in $(gs,gr)$. This also holds if there are fewer than $M$ solutions. Translate the second argument by $\ln|x|$ and normalize the resulting polynomial $P$ to have maximum coefficient one. Every solution now satisfies

~~~math
                     |P(gs,B(gs))|\le g^{A-2}                        \tag{6}
~~~

for small $g$, since both arguments have size $O(\ln(1/g))$.

Here are details that bound the number of integer samples in (6) independently of the interval and $P$.

* For fixed $D$, any nonzero $P(u,B(u))$ has a bounded number of zeros on the positive axis, with bound depending only on $D$. More generally use polynomials in $B(u)$ with coefficients polynomial in $u,e^{-u}$. With no $B$ present this follows for sums of polynomials times $e^{-ju}$ by multiplying by an exponential to bring one term to exponent zero and differentiating enough times to remove that polynomial, then using Rolle's theorem. For positive degree in $B$ divide by the leading coefficient away from its bounded number of zeros and differentiate. Clearing its square and the factor $1\pm e^{-u}$ reduces the degree in $B$, with the other degrees bounded in terms of the old ones. If the derivative is identically zero the quotient is constant on those intervals. Otherwise apply induction and Rolle. All functions before division are analytic, so a function zero on an open subinterval is identically zero. Consequently the sublevel set in (6) has boundedly many components by applying this argument at both boundary levels. For a constant polynomial of norm one the set is empty.
* On $g\le u\le gL$, some derivative of $P(u,B(u))$ of order through a fixed $N_D$ has magnitude at least $g^{C_D}$, for constants depending only on $D$. To verify this at a point $u$ use the basis of monomials in $v-u$ and $B(v)-B(u)$ of degree at most $D$. Their derivatives at $v=u$ are rational functions of $e^{-u}$, with denominators powers of $1\pm e^{-u}$. At each $u>0$ the infinite matrix of derivatives has full column rank. Otherwise analyticity gives a polynomial identity between $v$ and $B(v)$. In such an identity take the lowest power of $B$ present, divide it out and send $v$ to infinity. The coefficient polynomial of that power tends to zero by exponential decay of $B(v)$, an impossibility. Some finite truncation of the matrix thus has a nonzero rational minor. It has only finitely many zeros in $(0,1)$, at each of which extend the truncation to obtain full rank. For this common truncation the sum of squares of the maximal minors is a positive rational function on $(0,1)$ bounded below by a positive constant times a fixed power of $e^{-u}(1-e^{-u})$. This gives a power lower bound in $g$. Entries are at most polynomial in $1/g$, and the inverse coordinate translation costs only a power of $\ln(1/g)$. The claimed derivative bound follows by the inverse minor formula.
* Each component in (6) has length less than $g$ once $A$ is large enough in terms of $D$. Indeed derivatives through order $N_D+1$ are bounded by $g^{-C'_D}$ there. An interval of length $g$ would contain an interval of length $g^K$ for a sufficiently large fixed $K$. Interpolating at $N_D+1$ equally spaced points in the latter interval bounds every derivative of order $j\le N_D$ at its left endpoint by
  $O_D(g^{A-2-Kj}+g^{K(N_D+1-j)-C'_D})$, by Taylor's theorem and inversion of a fixed Vandermonde matrix. Take $K>C_D+C'_D+2$, then enlarge $A$ to contradict the lower bound.

Thus each interval in the cover has $O_D(1)$ possible $s$, and for each $s$ there is at most one $r$. This proves (5).

## A positive Fourier sum compares the masses of two small intervals

Assume temporarily that the weights are symmetric with only $w_0=1,w_1,w_2$ on the nonnegative side, $0\le w_i\le Cg^i$ and $W(0)\le e^g$. Set $\omega=g^{3-\epsilon}$, take a large fixed $A>20$ to be specified below, and let $N$ be arbitrary. Starting from zero, at each step replace the current real state $x$ by $\beta x+c$ with weight $w_c$. Denote the resulting measure at time $n$ by $\mu_n$. Define

~~~math
   U=\sum_{n=0}^N e^{-\omega n}\mu_n,\quad E_b=U([-g^b,g^b]),
   \qquad M(r)=\int e^{\mathrm i rx}\,dU(x),\quad
                      I(R)=\int_0^R M(r)\,dr .
~~~

All estimates with $O_g(1)$ may depend on $g$ and the fixed parameters but are independent of $N$. The Fourier transform $M$ is even and nonnegative because it is a sum of products of the positive $W$. For $b\ge0$,

~~~math
                      E_b\asymp g^b I(g^{-b}).                       \tag{7}
~~~

For the upper bound use $(\sin(x/(2g^b))/(x/(2g^b)))^2$, bounded below on the interval and with triangular Fourier transform supported in $[-g^{-b},g^{-b}]$. For the lower bound integrate $(1-|x|/g^b)_+$, whose Fourier transform is nonnegative and bounded below by a constant times $g^b$ on that frequency interval.

We claim

~~~math
         I(1)\ll_A(g/\omega)E_A+O_g(1),\qquad
                         E_4\ll_A E_A+O_g(1).                       \tag{8}
~~~

Indeed $M(r)\le 1+e^{-\omega}W(r)M(\beta r)$ by truncation. Integrating through one and using $W(r)\le\beta$ shows that

~~~math
            \int_1^\beta M(r)\,dr\ge(e^\omega-1)I(1)-e^\omega .
~~~

On the other hand, for $r\ge1$ and $\beta^k r\le g^{-A}$, iteration using (4) gives $M(r)\ll_A k+M(\beta^k r)$. Integrate this over $[1,\beta]$ for the last $\lfloor1/g\rfloor$ consecutive integers $k$ with $\beta^{k+1}\le g^{-A}$. Their images are disjoint up to endpoints and each $\beta^{-k}\ll g^A$. Averaging gives an upper bound $O_A(g^{A+1}I(g^{-A}))+O_g(1)$ on the preceding integral. This proves the first comparison by (7). For the second use the same iteration over $1\le r\le g^{-4}$ with $\beta^k$ between $\beta^{-1}g^{4-A}$ and $g^{4-A}$. We obtain

~~~math
                E_4\ll_A g^4 I(1)+g^A I(g^{-A})+O_g(1),
~~~

which proves (8). A fixed interval $[-C_0,C_0]$ with $C_0\ge1$ has mass $O_{C_0}(I(1))$ by the same upper kernel.

## Counting the last nonzero digits

Write $V_a$ for the part of $E_a$ coming from paths whose final digit is nonzero. Fix $b\ge4$. We prove, for a sufficiently large fixed $a$ depending on $b,\epsilon$,

~~~math
 V_a\ll_{b,a,\epsilon}
        g^{3-\epsilon/2} E_b+g^{1-\epsilon/8} V_b+g^6 I(1).           \tag{9}
~~~

Take $B_0=b+2$, use the corresponding $L$ in (5) with $\eta=\epsilon/4$, and choose $a$ large enough to use $a$ for its exponent $A$, with $a>B_0+12$.

Look backwards from the last nonzero digit until either we have $R$ nonzero digits, or encounter a gap greater than $L$ between nonzero digits, or reach the beginning. Here $R$ is a sufficiently large fixed integer depending on $a,b$. Write $j\le R$ for the number retained, $x$ for the state immediately before their first digit and $1=s_1<\cdots<s_j$ for their positions relative to that state. Thus successive differences are at most $L$ and

~~~math
       \left|x+\sum_{i=1}^j c_i\beta^{-s_i}\right|
                               \le g^a\beta^{-s_j}.                   \tag{10}
~~~

We sum products of digit weights over the possible suffixes for fixed earlier state. The discount factors of the suffix can always be dropped for an upper bound.

### Fewer than $R$ nonzero digits

First suppose $|x|\le g^b$. The case $j=1$ is impossible. At $j=2$ two digits of modulus one cannot give (10), since even adjacent powers have difference at least $\beta^{-1}(1-\beta^{-1})$. If one has modulus two, the weight is $O(g^3)$ and at most one gap works for given digits, since consecutive possible magnitudes differ by a relative factor $\beta$.

For $3\le j<R$ fix all digits and the first $j-3$ gaps. If the last two digits have modulus one, (5) applied after multiplying by $\beta^{s_{j-2}}$ bounds the remaining two gaps by $O(g^{-\epsilon/4})$ choices. If either has modulus two, allow all $L$ values of the next gap and use uniqueness for the last gap. Including the unrestricted early choices, the total weight for each $j$ is bounded by

~~~math
            O_R\big(L^{j-3}(g^{j-\epsilon/4}+Lg^{j+1})\big)
                                 \ll_{R,\epsilon} g^{3-\epsilon/2}.
~~~

Summing against the earlier states gives the first term in (9).

Now suppose $|x|>g^b$. There must be a preceding nonzero digit, followed by $d\ge L$ zeros. Its output state $y$ obeys $x=\beta^d y$. Since $|x|\le2R+1$ by (10), $|y|\le g^b$ for all small $g$. For fixed $y$, digits and internal gaps of the suffix, **at most one** $d$ can work, since two admissible values of $\beta^d y$ differ by at least $(\beta-1)g^b>2g^a$. The total suffix weight per $y$ is therefore at most

~~~math
          O_R\left(\sum_{j=1}^{R-1}g^j L^{j-1}\right)
                              \ll_{R,\epsilon}g^{1-\epsilon/8}.
~~~

We sum here against states just after a nonzero digit. This gives $V_b$ in the second term of (9) and avoids a sum over arbitrary lengths of zero strings.

### A fixed large number of nonzero digits

For $j=R$ and any $|x|\le 2R+1$ we bound the suffix weight by $O(g^6)$. We can fix all digits since $R$ is constant. Partition the integers $1,\ldots,RL$ into $R$ consecutive intervals of length $L$. Allow the $R-1$ positions after the first one to lie anywhere in these intervals. The following estimate holds for each interval after subtracting its left offset, with any fixed digits $`c_i\in\{\pm1,\pm2\}`$, any real $y$ and some sufficiently large fixed $K$,

~~~math
      g^K\#\left\{(d_1,\ldots,d_K)\in[1,L]^K\cap\mathbb Z^K:
                 \left|y+\sum_{i=1}^K c_i\beta^{-d_i}\right|
                                \le g^a\right\}\ll g^8 .               \tag{11}
~~~

Indeed majorize the interval indicator by a constant times the squared sinc kernel from (7). The resulting upper bound is

~~~math
      C g^a\int_0^{g^{-a}}
               \prod_{i=1}^K\left|g\sum_{d=1}^L
                     \exp(\mathrm i r c_i\beta^{-d})\right|\,dr .
~~~

Through $g^{-B_0-2}$ use the bound $gL$ on each factor. Beyond it reverse the order and partition into intervals of length at most $1/g$. The absolute starting frequencies lie between $g^{-1/16}$ and $g^{-a-1}$ for small $g$. Thus (3) gives a bound $O_{a,b}(g^{\delta_{a+1}}\ln(1/g))$ per factor. Taking $K$ sufficiently large proves (11).

Choose $R=20K+2$. If one interval contains at least $K$ of the variable positions, fix all the others. Multiplying (10) by $\beta$ to the power of that interval's left offset gives tolerance at most $g^a$, so (11) applies. The unrestricted choices cost at most powers of $\ln(1/g)$ after including weights, giving the claimed $O(g^6)$.

Otherwise at least twenty intervals contain a variable position. Select eight of those intervals with no two adjacent and one such position in each, and fix every other position. There is at most one assignment to the eight selected positions. Indeed at the first differing position of two assignments, with larger power of magnitude $D$, the change is at least $(1-\beta^{-1})D$. All later selected terms together change by at most $32\beta^{-L}D$, and each tolerance in (10) is at most $g^a D$. This contradicts (10) for small $g$. Including weights, the cost is $O_R(g^8(gL)^{R-9}g)$, also $O(g^6)$. The choices of interval assignments and selected indices cost only a fixed factor. Integrating over the bounded range of $x$ now proves the final term of (9).

## Closing the estimate

Choose $a_0=4$ and successively $a_1,a_2,a_3$ using (9) with $b=a_{i-1}$, taking $A=a_3$ in (8). For every one of these exponents $E_{a_i}\le E_4\ll E_A+O_g(1)$ by (8), and $g^6 I(1)\ll g^{4+\epsilon}E_A+O_g(1)$. Starting with $V_4\le E_4$, three iterations of (9) yield

~~~math
                    V_A\ll g^{3-\epsilon/2}E_A+O_g(1).
~~~

A final zero digit contributes at most $e^{-\omega}E_A$, since the preceding state lies in the same interval. Adding the starting mass gives

~~~math
         (1-e^{-\omega})E_A\le1+V_A\ll g^{3-\epsilon/2}E_A+O_g(1).
~~~

Since $\omega=g^{3-\epsilon}$, absorption gives $E_A=O_g(1)$ uniformly in $N$. In particular $`Z_m(w)=\mu_m(\{0\})\ll_g e^{m\omega}`$ by setting $N=m$. Concatenation gives $Z_{km}(w)\ge Z_m(w)^k$. Sending $k$ to infinity removes the prefactor and proves the desired bound for the truncated digit weights.

## The three generating functions

For each series the integral of the product of the one-site Fourier series over the character torus counts exactly the returns by orthogonality, since conjugation preserves the integer equalities. The first signed weight in (2) is already covered. The second has sum of weights $2e^z-1=e^g$. Truncating at modulus two drops $O(g^3)$ in uniform norm, and the truncated factor is at least $1/2$, so restoring the tail costs $O(mg^3)$ in the log integral.

For $0\le t\le\tau$ apply the same argument to the Fourier coefficients of $e^{t\cos y}/I_0(t)$. They are symmetric, nonnegative, with constant coefficient one, total at most $e^g$ and tail beyond modulus two of size $O(g^3)$ by expansion. Here $t-\ln I_0(t)$ increases strictly, since its derivative is the tilted mean of $1-\cos y$, and the expansion at zero gives the stated $\tau$. For $t>\tau$ use $F_m(t)\le e^{m(t-\tau)}F_m(\tau)$. This proves (1).

For the limiting lower bound, the diagonal alone gives $I_0(t)^m$. Also $e^{-mt}F_m(t)$ is the probability that the sums of two lists of independent Poisson multiplicities of mean $t/2$ per site coincide. At fixed $t$, restricting each list to total size at most $(1+t)m$ retains at least half its mass. Such a list has at most $e^{mH}(C_t m)^d$ readings by [norm packing](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths), with $d$ the degree and $H=\ln M(\alpha)$. Cauchy–Schwarz gives the lower rate $t-H$, as needed for $H=g$.

## At the integer for disjoint lists

Use a [lifted sequence with the shorter factorial crossing](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts) with a Salem lift. Thus $m=\lfloor n/2\rfloor$, $d\le\sqrt n$, $g=H\to0$, $g\gg 1/\ln^3(2n)$. Counts through list length $m$ agree at the prime and the unit, since a nonzero difference would have log absolute norm at most $d\ln(2m)+mg=o(n)$. With $A_j$ counting all returning pairs of ordered lists of length $j$, $D_j$ those with no common positions and $P_j=D_j/A_j$, write

~~~math
 \begin{aligned}
   M_j&=A_j/m^{2j},\quad
   q=\min\{j\ge1:M_j\ge(2j)!/(2j)^{2j}\},
   \\ U&=m q^2 A_{q-1}/A_q,\qquad h_*=\lceil U\rceil .
 \end{aligned}
~~~

We obtain

~~~math
 \boxed{\begin{aligned}
       q/m&=g/2+O_\epsilon(g^{3-\epsilon}),
       \\ U/m&=g^2/4+O_\epsilon(g^{3-\epsilon}),
       \\ -\ln P_{h_*}&\ge h_*-O_\epsilon(mg^{3-\epsilon}).
 \end{aligned}}                                                       \tag{12}
~~~

Indeed for $s=j/m$, keeping the balanced terms in $F_m(\tau)$ and using Stirling gives

~~~math
        \frac{\ln M_j}m\le
           2s(\ln(2s/\tau)-1)+\tau-g+O_\epsilon(g^{3-\epsilon})
                              \qquad(1\le j\le m).                   \tag{13}
~~~

Here and below the degree and Stirling errors $O(d\ln(4m)/m)$ are smaller than any fixed positive power of $g$. At $s=q/m\sim g/2$, the left side is at least $-2s$. Thus $2s\ln(\tau/(2s))\le\tau-g+O_\epsilon(g^{3-\epsilon})$. At $s=g/2$ the left side is $\tau-g+O(g^3)$ and its derivative near this point tends to $-2$ for $s\sim g/2$. This gives the lower bound on $q$. For the upper bound $M_j\ge e^{-mg}(10m)^{-d}$ by the same norm packing and Cauchy–Schwarz, giving a factorial crossing by $mg/2+O(d\ln(4m))$.

The right side of (13) without its error has derivative $O(g)$ at $s=q/m$ and second derivative $O(1/g)$ throughout $s\sim g/2$. Its value there differs from $-2q/m$ by $O_\epsilon(g^{3-\epsilon})$. Bound the increment $\ln(M_q/M_{q-1})$ from below by the backward secant over $\lfloor m g^{2-\epsilon/2}\rfloor$ indices by log convexity, using (13) at the earlier endpoint. This gives

~~~math
               -C_\epsilon g^{1-\epsilon/2}\le\ln(M_q/M_{q-1})\le0.
~~~

This proves the assertion about $U$.

At $`h=h_*`$ the disjoint count has
$D_h z^{2h}/(h!)^2\le Z_m(w)$ by the second weight in (2), since each disjoint table is specified by its signed multiplicities. Also $A_h/(h!)^2\ge\binom mh$ by identical sets. Thus

~~~math
           -\ln P_h\ge h(1+\ln(mz^2/h))
                           -O_\epsilon(mg^{3-\epsilon}+h^2/m+\ln m).
~~~

Since $z=g/2+g^2/8+O(g^3)$, this proves (12).

The error in (12) is still larger than the $`h_*^2/m`$ scale of the [required comparison](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts), which is of order $mg^4$ here. The next result computes that correction on specially chosen powers under the hypothesis of a vanishing Salem gap.

## A selected sequence and the cost to every fixed order

There is a sharper conclusion if we are free to choose powers of the Salem lifts. Suppose there are Salem numbers tending to one. Then for each fixed integer $J\ge5$ we can choose such numbers, taking positive integer powers, and eligible reductions with $g\to0$ as above for which, with $t_0=\tau/2$ and $z=\ln((1+e^g)/2)$,

~~~math
 \boxed{\begin{aligned}
         U/m&=t_0^2+O_J(g^J),
         \\ -m^{-1}\ln P_{h_*}
                &=\tau-g-2t_0^2\ln(t_0/z)+O_J(g^J).
 \end{aligned}}                                                       \tag{14}
~~~

On these reductions $q/m=g/2-g^3/64+O(g^4)$. In fact one sequence works for all fixed orders by diagonal selection. In particular the [upper bound (2) at the chosen length](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts) is attained through its second term,

~~~math
              -\ln P_{h_*}=h_*-\frac54\frac{h_*^2}{m}+O(mg^5).
                                                                         \tag{15}
~~~

This is a necessary consequence of the hypothetical Salem sequence. In the proof the only change of the algebraic number is raising it to a positive integer power. We choose the reducing primes after this change.

### Choosing the parameters independently of the forbidden relations

Fix $K=4J+20$. We first improve the error in (1) and (2) to $O_K(g^K)$ at selected logs. In the real-state proof allow digits of modulus at most $K$ with $w_i\le C_K g^{|i|}$, $w_0=1$, $w_{-i}=w_i$, $\sum_i w_i\le e^g$. We can take $C_K$ large enough for every application below. The proof of (4) still works since $W(r)=1+2w_1\cos r+O_K(g^2)$. Use $\omega=g^K$. For any fixed $A>a_0\ge K+3$ the same proof as (8), replacing $4$ by $a_0$, gives

~~~math
      I(1)\ll_{A,K}g^{1-K}E_A+O_g(1),\qquad
                    E_{a_0}\ll_{A,K} E_A+O_g(1).
~~~

The following choices avoid any dependence of the required number of digits on $a_0$ or the exponent $b$ of a previous interval.

* First fix $a'=4K+20$. Apply (11) with $B_0=6$, intervals of length $L'=\lceil6\ln(1/g)/g\rceil$, exponent $a'$ and digits of modulus at most $K$. The same proof gives a bound $O_K(g^{2K+4})$ instead of $O(g^8)$ by choosing the number of variable positions $K'$ sufficiently large depending only on $K$. Indeed the low-frequency part is $O(g^{a'-8}(gL')^{K'})$ and the higher part gains a fixed power of $g$ per variable position by (3).
* Fix $R=20(K+1)K'+2$. For **any fixed** $b\ge a'$ take the gap cutoff $L=\lceil (b+2)\ln(1/g)/g\rceil$ in the backwards argument. In the case of $R$ retained digits partition $[1,RL]$ into intervals of length $L'$ instead, allowing a last shorter interval. There are $O_{b,K}(1)$ intervals. If one contains $K'$ variable indices, apply the preceding bound on the entire interval after shifting the offset, for any final tolerance $g^a$ with $a\ge a'$. We may extend the last short interval to length $L'$ for this upper bound. If none does, choose $2K+2$ variable indices in pairwise nonadjacent intervals, which is possible by the choice of $R$. The uniqueness argument after (11) holds with $\beta^{-L'}$ in place of $\beta^{-L}$. Thus after allowing powers of $\ln(1/g)$, the total from $R$ retained digits is $O_{b,K}(g^{2K} I(1))$.

Now fix $D=10R^2$ and $a_0=\max(2D,a')$. Choose small $g$ for which

~~~math
    \left|\sum_{i=1}^j c_i e^{-g s_i}\right|>2g^{a_0}
       \quad\left(1\le j\lt R,\ 1=s_1<\cdots\lt s_j\le g^{-2},
                           \ 1\le |c_i|\le K\right),                   \tag{16}
~~~

with integer digits and indices. For each fixed $b\ge a_0$, all the positions in (10) are at most $RL<g^{-2}$ for sufficiently small $g$. Thus at $j<R$ the case $|x|\le g^b$ is impossible for any $a\ge b+3$. For $|x|>g^b$ the preceding output state is still bounded by $(KR+1)\beta^{-L}\le g^b$ and the zero-run length is unique. The corresponding term is $O_{b,K}(g^{1/2}V_b)$.

Consequently $V_{b+3}\ll_{b,K} g^{1/2}V_b+g^{2K}I(1)$ for all the finitely many levels needed. Take $A=a_0+3(2K+2)$. Starting at $V_{a_0}\le E_{a_0}$ gives $V_A\ll_K g^{K+1}E_A+O_g(1)$. Absorption and concatenation work as before. Restoring Fourier coefficients beyond $K$ costs only $O_K(g^{K+1})$ per site for the weights in (1) at $t\le \tau$ and in (2). This proves the stated improvements under (16).

### Finding suitable powers

For arbitrarily small $\delta>0$, (16) holds on a nonempty open interval in $[\delta,2\delta]$. To see this, allow all exponent lists through $\delta^{-2}$ and fix one list and its digits. Write $P(u)=\sum_i c_i e^{-s_i u}$. The set where $|P(u)|\le\delta^D$ has $O_R(1)$ components, since either boundary equation is an exponential polynomial with at most $R+1$ terms, as in the Rolle argument for (6).

Each component has length at most $\delta^{3R+4}$. Indeed with $\partial$ denoting differentiation,

~~~math
       \prod_{i=2}^j(\partial+s_i)P(u)
                    = c_1 e^{-u}\prod_{i=2}^j(s_i-1)
~~~

has constant sign and magnitude at least $1/2$. If a component contained an interval of length $\lambda=\delta^{3R+4}$, integrate the identity against a nonnegative smooth bump of integral one supported inside this interval. Use a fixed bump rescaled to this length. Integration by parts bounds the left integral by $O_R(\delta^D(\lambda^{-1}+\delta^{-2})^{R})=o(1)$, a contradiction. There are $O_{R,K}(\delta^{-2R})$ lists including digits, so the excluded length is $o(\delta)$. Outside the closed exceptional sets $\delta^D>2(2\delta)^{a_0}$ for small $\delta$, as required.

Logs of positive powers of Salem numbers tending to one meet every such open interval, since the mesh of their positive multiples tends to zero. A positive integer power is again a Salem number. The images of its conjugates are the corresponding powers, with one outside, one inside and the remaining images on the circle. A conjugate on the circle cannot become a root of unity. In particular the log measure of the new number equals its selected log $g$.

Take arbitrarily large primes at which the minimal polynomial has a root. For completeness, if only finitely many primes occurred, let $B$ be their product. At integers divisible by $B$ the polynomial, whose constant term is a unit, is coprime to $B$ and has unbounded absolute value, a contradiction. At large enough bit lengths $n$ one has $d\le\sqrt n$, $g\gg 1/\ln^3(2n)$, and a reduced root has order at least $n$. Otherwise the norm of a nonzero $\beta^j-1$ for $j<n$ would be divisible by the prime but have log at most $d\ln2+ng<\ln p$. The same norm argument transfers list counts through length $m$. These reductions also have ordinary binary log support at most $ng+d\ln(3n)=o(n)$. The asymptotic $q/m\sim g/2$ used in (12) follows here directly from (13). At $j/m\sim c g/2$ for fixed $0<c<1$ it gives $\ln M_j<-2j$, so all earlier lengths fail by log convexity. Norm packing gives the same upper estimate as before.

### The unrestricted coefficient at the selected length

Use the [smooth rate (3) and (4)](halving-a-cayley-return-by-exchanging-two-prefixes.md#recovering-a-smooth-rate-with-a-finite-error) for the unit and put $f(s)=\Phi(s)-2s(\ln s-1)$. This is concave and differentiable on $s>0$. For $a_j=A_j/(j!)^2$, the uniform approximation at the lifted prime is

~~~math
        \ln a_j=m f(j/m)+O(d\ln(4m))\qquad(1\le j\le m).
~~~

Write $W_0(v)=\sum_{l\ge0}v^l/(l!)^2=I_0(2\sqrt v)$ and set

~~~math
          v=t_0^2,\qquad s_L=v W_0'(v)/W_0(v)
                                 =v-v^2/2+O(v^3).
~~~

We claim uniformly on $s_L\le s\le t_0$ that

~~~math
                  f(s)=\tau-g-2s\ln t_0+O_K(g^K).                 \tag{17}
~~~

For the upper bound take the limiting rate at the unit in the inequality $a_j t_0^{2j}\le F_m(\tau)$ and use the strengthened (1). At $s=t_0$ the matching lower bound follows from $\Phi(t_0)\ge-g$ by norm packing. At $s=s_L$ use the diagonal contributions $[u^j]W_0(u)^m$ to $a_j$. Under the tilt $v$ these coefficients, normalized by $W_0(v)^m$, give the distribution of a sum of independent integer variables of mean $s_L$ each and finite variance. As $m\to\infty$ at fixed unit, some $j/m\to s_L$ has probability $\exp(-o(m))$ by Chebyshev's inequality on a window of radius $m^{2/3}$. This gives the matching lower bound since $\ln W_0(v)=\tau-g$. Concavity between the endpoints proves (17).

By (12), $q/m=g/2+o(g^2)$ lies inside the interval of (17) with distance at least a fixed positive multiple of $g^2$ to either endpoint, since $t_0=g/2+g^2/8+O(g^3)$. Secants at this scale give $f'(q/m)=-2\ln t_0+O_K(g^{K-2})$. The smooth increment estimate and the degree bound then give

~~~math
  \ln(U/m)=-f'(q/m)+O\left(\sqrt{d\ln(4m)/q}\right)
                         =2\ln t_0+O_K(g^{K-2}).
~~~

Hence $`h_*/m=v+O_K(g^K)`$, which is still inside the interval by the expansion of $s_L$. Formula (17) now gives

~~~math
            m^{-1}\ln a_{h_*}
                  =\tau-g-2(h_*/m)\ln t_0+O_K(g^K).                \tag{18}
~~~

We can also read the factorial crossing itself from (17). With $s=q/m$, the two tests at $q$ and $q-1$, monotonicity of $M_j$ and Stirling give $0\le\ln M_q+2q\le O(\ln m)$. The smooth approximation and (17) therefore give

~~~math
                  2s\ln(t_0/s)=\tau-g+O_K(g^K).
~~~

At $s=g/2$ the left side is $g\ln(1+(\tau-g)/g)=\tau-g-g^3/32+O(g^4)$. Its derivative between $g/2$ and $q/m$ is $-2+O(g)$ by (12), giving $q/m=g/2-g^3/64+O(g^4)$.

### The disjoint coefficient at that exact length

At the unit let $b_i(l)$ count disjoint returning list pairs of length $i$ on $l$ consecutive sites, divided by $(i!)^2$. For $r>0$ small put

~~~math
    Q_r(y)=e^{r e^{\mathrm i y}}+e^{r e^{-\mathrm i y}}-1,\qquad
    \psi(r)=\ln(2e^r-1),\qquad
    B_l(r)=\sum_{i\ge0} b_i(l) r^{2i}
           =\mathbb E_{\chi,\phi}\prod_{j\lt l}Q_r(y_j+\phi).
~~~

Here $\phi$ is an independent uniform angle. Its integration imposes balance of the positive and negative lengths. Both counts use nonnegative factorial coefficients. We claim for $z\le r\le 2z$,

~~~math
      \ln B_l(r)=l(\psi(r)-g)+O_K(lg^K+d\ln(4l)).                    \tag{19}
~~~

For the upper bound $Q_r(y)>0$ and $Q_r(y)/Q_z(y)\le Q_r(0)/Q_z(0)$ for all small $g$. Indeed in the variable $u=\cos y$ the factor is $2e^{ru}\cos(r\sqrt{1-u^2})-1$. Its logarithm has mixed derivative in $r,u$ equal to $2$ at $r=0$ and continuous uniformly on $-1\le u\le1$, by the cosine series. Thus the ratio increases in $u$. Use $\psi(z)=g$ and $B_l(z)\le Z_l(w)$ from the strengthened (2).

For the lower bound the same differentiability gives $\partial_u\ln Q_r=O(r)$, hence $Q_r(y)/Q_r(0)\ge\exp(-Cr(1-\cos y))$. Integrating the product of these lower bounds gives the collision probability for two independent lists of Poisson multiplicities of mean $Cr/2$ at each site, with **both** the sum and cardinality required to agree. Restrict each list to cardinality at most $l$, retaining at least half its mass. Norm packing and the $l+1$ possible cardinalities give a lower bound $\exp(-lg-O(d\ln(4l)))$, proving (19).

Put $`h=h_*`$, $\rho=g^{J+2}$, $r=z+\rho$, $\sigma=r\psi'(r)/2\sim g/2$ and $l=\lfloor h/(\sigma+3\rho)\rfloor\asymp mg$. Under the distribution with weights $b_i(l)r^{2i}/B_l(r)$, the probability of $|i/l-\sigma|>\rho$ is at most $2e^{-l\rho^2}$ eventually. Indeed apply the exponential Markov bound with $r$ replaced by $r e^{\pm\rho}$ in (19), both arguments still in its interval. The change in $\psi$ is $\pm2\sigma\rho+O(g\rho^2)$ and both errors in (19) are $o(l\rho^2)$. Thus some $i$ in this window has

~~~math
              \ln b_i(l)\ge -2i\ln r-O_K(lg^K+d\ln(4m)).
~~~

Here $\psi(r)\ge g$, and the choice among at most $2l+1$ indices costs only a logarithm. The missing length $a=h-i$ satisfies $a\asymp l\rho$, so $d\ln(4m)=o(a)$. In the next $\lceil a/g\rceil=o(m)$ sites there is a disjoint pair of $a$-sets with equal readings. Indeed the log binary support of this interval is $O(a)$ by norm packing. The [fixed-distance estimate (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) gives positive count, since its negative error is $(O(g))^a$. Append this one table of weight one. The two disjoint intervals recover the constituent tables, hence $D_h/(h!)^2\ge b_i(l)$ after reduction. Since $h\ln(r/z)+a|\ln z|=o(mg^J)$, this and the upper estimate at $z$ yield

~~~math
                 m^{-1}\ln(D_h/(h!)^2)
                              =-2(h/m)\ln z+O_J(g^J).              \tag{20}
~~~

Subtract (20) from (18) to obtain (14). Finally

~~~math
   \tau-g=v-v^2/4+O(v^3),\qquad
         2\ln(t_0/z)=g^2/4+O(g^3)=v+O(g^3),
~~~

since $t_0=g/2+g^2/8+g^3/16+O(g^4)$ and $z=g/2+g^2/8+O(g^4)$. This proves (15). For one sequence realizing every fixed order, take successively increasing $J$ and at each step choose $g$ so small that the constants in (14) times $g$ are at most one.

The integer test needs a cost at least $`h_*-h_*^2/m+O(mg^6)`$ on this scale. The coefficient $5/4$ in (15) therefore identifies a specific obstruction. A proof of that test must exclude these selected lifts. The expansion does not do so.

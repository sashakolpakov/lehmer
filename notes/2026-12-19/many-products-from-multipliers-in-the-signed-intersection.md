# Many products from multipliers in the signed intersection

For a slow binary word $A$ at an algebraic unit, we give a lower bound for $|A+cA|$ for **every** $c$ in the order. It involves the positive archimedean log height of $c$ in the whole field. The error is measured against the loss on joining two words. In particular the number of multipliers that generate few new sums is bounded with leading coefficient one in the logarithm.

The proof uses a short additive shift. Different shifts avoid cancellation at different embeddings and avoid the factors in the formula for reduction. A harmonic weight on the periods gives a bound independent of the number of possible periods.

## Statement

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and $O=\mathbb Z[\alpha]$. Put $K=\mathbb Q(\alpha)$ and for $c\in O$ use

~~~math
         h_*(c)=\sum_{\sigma:K\hookrightarrow\mathbb C}
                    \ln\max(1,|\sigma c|),\qquad h=h_*(\alpha).
~~~

Thus $h$ is the log Mahler measure of $\alpha$. Complex embeddings count separately. For the set $A$ of sums of subsets of the first $n$ powers of $\alpha$, starting at one, put

~~~math
      S=\ln|A|,\qquad Q=2S-\ln|A+\alpha^n A|,
       \qquad s=S/n,\quad V=\ln(1/s),\quad E=\frac{\ln(2+V)}{1+V}.
~~~

Assume $s$ sufficiently small. The unit need not minimize any count.

**Theorem 1.** For every $c\in O$,

~~~math
         \boxed{\displaystyle
            \ln|A+cA|\ \ge\ S+\min(S,h_*(c))-O(EQ).}                  \tag{1}
~~~

For each fixed integer $m\ge2$ the more general estimate is

~~~math
     \boxed{\displaystyle
       \ln|A+cA+\cdots+c^{m-1}A|
               \ge S+(m-1)\min(S,h_*(c))-O_m(EQ).}                    \tag{2}
~~~

The sets use independent choices in the different copies. The constants are uniform in the degree and width.

For $0\le u<S-C_m E Q$ there are at most

~~~math
                 \exp\big(u+O_m(E Q+d\ln(2+u/d))\big)                \tag{3}
~~~

elements $c$ of the whole order for which the log count on the left of (2) is at most $S+(m-1)u$. In particular when $u\le Q$ the error in (3) is $O_m(EQ)$.

## A harmonic bound for periods

For every complex $z$ with $|z|\le1$ and integer $M\ge1$,

~~~math
                \sum_{r=1}^M\frac{\ln|1-z^r|}{r}\le C                \tag{4}
~~~

with an absolute upper bound, allowing negative infinity. By the maximum modulus principle applied to a product after clearing denominators it suffices to consider $z=e^{2\pi i x}$.

Work on one possibly truncated dyadic interval $N\le r<2N$, $r\le M$. Omit bounded $N$ at absolute total cost. Write $B=\lfloor N^{1/4}\rfloor$ and $\rho=\exp(-N^{-1/8})$. Since $|1-z^r|\le\rho^{-1/2}|1-\rho z^r|$, we may bound each logarithm above by

~~~math
       -\sum_{l=1}^B\frac{\rho^l}{l}\cos(2\pi lrx)+O(N^{-1/8}).
~~~

The tail bound follows by geometric summation. For every $l$ with distance $`\|lx\|_{\mathbb R/\mathbb Z}\ge N^{-1/2}`$, the weighted exponential sum over the interval has absolute value $O(N^{-1/2})$ by the geometric sum and summation by parts. These terms together cost $O(N^{-1/2}\ln N)$.

If any other $l$ occur, the nearest integers to $lx$ divided by $l$ all give the same reduced fraction $a/q$. Indeed the cross differences of the numerators before reduction are integers of magnitude at most $2B/\sqrt N<1$. Thus all exceptional frequencies are multiples of $q$. We may include all multiples of $q$ up to $B$ in this part, since the added frequencies satisfy the preceding small sum bound. Extending to infinity again costs $O(N^{-1/8})$. Their net contribution is

~~~math
            \frac1q\sum_r \frac{\ln|1-\rho^q e^{2\pi i qrx}|}{r}.
~~~

Write $\delta=|qx-a|\le N^{-1/2}$. If $N\delta\le1/16$, each logarithm is nonpositive since the angle modulo $2\pi$ has absolute value at most $\pi/4$. Otherwise the contribution is $O(1/(qN\delta))+O(N^{-1/8})$ in absolute value. Indeed truncate again at $B$, use $`\|j q x\|_{\mathbb R/\mathbb Z}=j\delta`$ for $jq\le B$, and sum the geometric bounds with weights $1/(qj)$. For each fixed fraction this upper bound, apart from the summable error, sums to $O(1/q)$ over dyadic $N$ with $N\delta>1/16$.

Finally each such fraction satisfies $|x-a/q|\le 1/(q\sqrt N)\le1/q^3$. Two distinct such fractions of denominators $3\le q\le q'$ satisfy $1/(qq')\le 2/q^3$, hence $q'\ge3q/2$. Thus the sum of the reciprocals of their distinct denominators is absolutely bounded. For $q\le2$ only boundedly many fractions occur. This proves (4).

Apply (4) at every conjugate of $\alpha$, inverting those outside the unit circle. Since $\alpha$ is nontorsion, the norms below are nonzero integers. We get

~~~math
       0\le\sum_{r=1}^M\frac{\ln|N_{K/\mathbb Q}(1-\alpha^r)|}{r}
                                  \le M h+C d .                       \tag{5}
~~~

In what follows $N$ on field elements denotes the absolute value of the field norm.

## Choosing a shift at all places

Let $F$ be the [full gcd used for all ideals](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric), of degree $f$. Recall

~~~math
                 d\le f\ll Q/V,\qquad h\le\ln M(F)\le s .
~~~

Remove every copy of the minimal polynomial of $\alpha$ from $F$, leaving $F_0$. Put $\beta=F_0(\alpha)\ne0$. Every monic divisor $G$ of $F$ with $G(\alpha)\ne0$ divides $F_0$. By the product formula for the coefficients of $F_0$ in terms of its roots, their one-norm is at most $2^f M(F_0)$. Consequently

~~~math
        \ln N(\beta)\le d(f\ln2+\ln M(F_0))+fh\ll f^2 .              \tag{6}
~~~

We claim that for every $c\in O$ some integer $0\le i<M=4f$ gives $b=c+\alpha^i\ne0$ satisfying both

~~~math
         \ln N(b)\ge h_*(c)-O(f),\qquad
                      \ln|O/(b,\beta)|\le O(f).                     \tag{7}
~~~

### The finite places

We first justify an index comparison which also works for a nonmaximal order. For $a,b\in O$ with $a\ne0$,

~~~math
      |O/(a,b)|\le
            |\mathcal O_K/(a,b)\mathcal O_K|.
~~~

Indeed every coefficient of the determinant of multiplication by $a+Zb$ in an integral basis of the order is divisible by $|O/(a,b)|$. Expand in columns, all of which lie in the ideal. The positive content of this polynomial is the norm of the extended ideal. To verify the last assertion, for each rational prime $p$ factor the polynomial into its $d$ linear factors over an algebraic closure of $\mathbb Q_p$. The minimum coefficient valuation is additive on products by reduction after rescaling the factors. A prime $\mathfrak p$ over $p$ with ramification index $e$ and residue degree $l$ supplies $el$ factors, each contributing $\min(v_{\mathfrak p}(a),v_{\mathfrak p}(b))/e$ with the rational valuation normalized at $p$. This proves the content identity.

For each prime ideal power $\mathfrak p^j$ dividing $\beta\mathcal O_K$ let $r$ be the order of $\alpha$ modulo that power. The indices $i$ with $c+\alpha^i=0$ in that quotient are absent or form one class modulo $r$. Their proportion in $[0,M)$ is at most $1/M+\mathbf 1_{r\le M}/r$. For each fixed $r$ the sum of $\ln N\mathfrak p$ over the powers of this order is at most $\ln N(1-\alpha^r)$, by counting valuations. Hence (5) and (6) give

~~~math
     \frac1M\sum_{0\le i\lt M} \ln|O/(\beta,c+\alpha^i)|
        \le \frac{\ln N(\beta)}M
             +\sum_{r\le M}\frac{\ln N(1-\alpha^r)}r\ll f .           \tag{8}
~~~

### The archimedean places

At each embedding set $z=\sigma\alpha$, $w=\sigma c$. Choose one index $j$ of smallest $|w+z^j|$ in $[0,M)$. Discard the union of these indices over the embeddings. At least $3M/4$ choices remain, none with $c+\alpha^i=0$.

For a remaining $i$,

~~~math
          |w+z^i|\ge\tfrac12|z^i-z^j|
                    =\tfrac12 |z|^{\min(i,j)} |1-z^{|i-j|}|.
~~~

Write $\ln^- t=\max(0,-\ln t)$. The positive part of
$\ln\max(1,|w|)-\ln|w+z^i|$ is at most

~~~math
             2\ln2+M|\ln|z||+\ln^- |1-z^{|i-j|}|.
~~~

Indeed use $|w+z^i|\ge|w|/2$ if $|w|\ge2\max(1,|z|^M)$ and the preceding distance bound otherwise, keeping the positive and negative radial terms on opposite sides of the unit circle. Each distance $r$ occurs at most twice for this embedding. Also

~~~math
       \sum_{\sigma}\ln^-|1-(\sigma\alpha)^r|
                         \le d\ln2+r h
~~~

by the nonzero integral norm and the corresponding positive log bound. As $\sum_\sigma|\ln|\sigma\alpha||=2h$, the sum of the archimedean losses over all remaining indices and embeddings is $O(Md+M^2h)$. Together with (8), averaging the two nonnegative costs gives (7).

## From the shift to the original multiplier

For this $b$ reduce $A$ modulo $bO$. In the [divisor formula (1)](all-ideals-at-a-single-slow-binary-word.md#statement), every $G$ vanishing at $\alpha$ has $S_G\ge S$. For every other $G$ the log size of its ideal in $O/bO$ is

~~~math
         \ln N(b)-\ln|O/(b,G(\alpha))|
                   \ge h_*(c)-O(f)
~~~

by (7) and divisibility into $\beta$. Thus the number $D$ of residues of $A$ satisfies $`\ln D\ge \min(S,h_*(c))-O(EQ)`$. Take a single representative for each residue for the first $m-1$ digits and the full $A$ for the last digit in base $b$. Their sums are distinct by reducing and then canceling $b$ repeatedly, in the domain $O$. This includes the trivial one-residue case. Hence

~~~math
             \ln\left|\sum_{l=0}^{m-1} b^l A\right|
                         \ge S+(m-1)\ln D.                            \tag{9}
~~~

Here powers multiply sets and the sum is a Minkowski sum. To replace $b$ by $c$, use the binomial theorem. The left hand set in (9) lies in $\sum_{j=0}^{m-1}c^j B_j$, where

~~~math
                  B_j=\sum_{l=j}^{m-1}\binom lj \alpha^{i(l-j)}A .
~~~

Each $B_j$ lies in a bounded digit set on the first $n+4mf$ powers, with digit bound depending only on $m$. In particular $|B_j+A|\le \exp(S+O_m(EQ))$ by counting the last $4mf$ sites separately and using the [digit estimate (13)](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut).

We spell out why this gives a comparison with single copies of $A$. Let $Z=\sum_{j=0}^{m-1}c^j A$ and $Z'=\sum_{j=0}^{m-1}c^j B_j$. For each $z'\in Z'$ choose one tuple of representatives $b_j\in B_j$. For arbitrary $a_j\in A$ record the tuple $(b_j+a_j)_j$ and the value $\sum_j c^j a_j\in Z$. Subtracting recovers $z'$ and hence the representatives, then the $a_j$. This injection gives

~~~math
                |Z'|\,|A|^m\le |Z|\prod_j|B_j+A|.
~~~

Together with (9) it proves (2) and hence (1).

### Counting the exceptional multipliers

There are at most $\exp(t+O(d\ln(2+t/d)))$ elements of $O$ of height $`h_*\le t`$. Indeed round the positive archimedean logarithms up to integers, choosing at most $\binom{\lfloor t\rfloor+2d}{d}$ lists by their total. For each list cover the real intervals and complex disks by boxes of diameter less than one at each embedding, using only one disk per conjugate pair. The number of boxes is at most $\exp(t+O(d))$ and two distinct integral points cannot be in the same box by the nonzero integral norm. Applying this with $t=u+O_m(EQ)$ in (2) proves (3), since $d\ln(2+Q/d)\ll EQ$ by $d\ll Q/V$.

## Fractional multipliers

For $\lambda=a/e\in K$, choose $a,e\in O$ with $e\ne0$. Write $\mathfrak g=(a,e)\mathcal O_K$ and put

~~~math
 H_*(\lambda)=\sum_\sigma\ln\max(|\sigma a|,|\sigma e|)
                                      -\ln N\mathfrak g .
~~~

This is independent of the representation by the norm formula. It equals $`h_*`$ for integral elements. The bound (1) extends to all of $K$ in the form

~~~math
       \boxed{\displaystyle
           \ln|A+\lambda A|\ge S+\min(S,H_*(\lambda))-O(EQ).}         \tag{10}
~~~

Indeed choose a shift $i$ as in (7) with $c$ replaced at the embeddings by $\lambda$. At the finite places use the integral ideal $\mathfrak b_i=(a+\alpha^i e)\mathfrak g^{-1}$ instead of the shifted principal ideal. Ignore a possible zero numerator when taking the final choice. At every prime ideal $\mathfrak p$, divide both $a,e$ locally by a uniformizer to the power $v_{\mathfrak p}(\mathfrak g)$. At least one resulting coefficient is a local unit. The congruence for $\mathfrak p^j\mid\mathfrak b_i$ is therefore impossible or is one class of indices modulo the order of $\alpha$ at this power. This gives the bound (8) for the norm of the ideal sum $\mathfrak b_i+\beta\mathcal O_K$. The same archimedean proof, using $w=\sigma\lambda$, gives at the chosen shift

~~~math
      \ln N\mathfrak b_i\ge H_*(\lambda)-O(f),\qquad
                    \ln N(\mathfrak b_i+\beta\mathcal O_K)\ll f .
~~~

Here and below a norm of an ideal is its index in the maximal order. Put $b=a+\alpha^i e$ and use the ideal $`\mathfrak a=\{v\in O:ev\in bO\}`$ of the original order. The image of $G(\alpha)O$ modulo $\mathfrak a$ has size

~~~math
          \frac{N(b)}{|O/(b,eG(\alpha))|}
                \ge \frac{N\mathfrak b_i}
                             {N(\mathfrak b_i+G(\alpha)\mathcal O_K)}
~~~

by the index comparison, since locally $\mathfrak g^{-1}(e)$ is a unit ideal wherever $\mathfrak b_i$ has positive valuation. Thus as before the image of $A$ modulo $\mathfrak a$ has log size at least $`\min(S,H_*(\lambda))-O(EQ)`$. Taking representatives for the first digit gives distinct sums with a second digit multiplied by $b/e$. Canceling the shift by the injection after (9) with $m=2$ proves (10).

## Consequences at the actual minimizing prime

At an integer width $n$ take any minimizing pair $p,x$ of the [ordinary experiment](ordinary-decreases-persist-at-every-later-width.md#the-ordinary-experiment), with $p$ of bit length $n^2$ and $`\mathop{\mathrm{ord}}_p(x)\ge n^2`$. Use $A_x$ for its binary set and $S,Q,s,V,E$ as in the statement computed in the prime field. Take $s$ sufficiently small. Define

~~~math
                C=(A_x-A_x)\cap x^n(A_x-A_x).
~~~

For fixed $m\ge2$ set

~~~math
       U_m(c)=\frac{\ln|A_x+cA_x+\cdots+c^{m-1} A_x|-S}{m-1}.
~~~

For all $0\le u<Q-C_m E Q$ we have

~~~math
         \boxed{\displaystyle
              \#\{c\in C:U_m(c)\le u\}
                                    \le \exp(u+O_m(EQ)).}           \tag{11}
~~~

The same upper bound holds on **all** of $A_x-A_x$ in this range. Indeed lift the winner to the minimizing unit $\alpha$, for which the ordinary counts through double width are preserved. Choose one signed representative of each $c$ in width $n$. All the sums in (11) now have integral polynomial representatives of degree at most $mn$ with coefficient one-norm $O_m(n^m)$. Any nonzero difference at $\alpha$ has log absolute norm at most

~~~math
                     O_m(d\ln(2n)+n h)=o(n^2).
~~~

It cannot vanish after reduction, since $p$ would divide its norm by the determinant of multiplication in the order. Consequently the counts transfer exactly and (3) applies. For (10) the same argument with cleared denominators applies to every ratio of two signed readings with nonzero denominator in the prime field. In fact if $|A_x+y A_x|<|A_x|^2$, a collision always supplies such a ratio for $y$.

By [the two shared-return injections](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut), $\ln|C|=Q+O(EQ)$. In particular for fixed $0\lt\epsilon\lt1$ and $s$ sufficiently small, outside a fraction at most $\exp(-\epsilon Q/2)$ of the elements of $C$ we have

~~~math
        \ln|A_x+cA_x+\cdots+c^{m-1}A_x|
                          \ge S+(m-1)(1-\epsilon)Q .                 \tag{12}
~~~

Neither (11) nor (12) needs a restriction on the next minimum.

## The probability of returning to the word after multiplication

There is a direct consequence of (11) which needs only pairs of sets in one prime cycle. Let $D\subseteq A_x-A_x$ contain zero, let $b=\ln|D|$ and assume $b\le Q+O(EQ)$. For each $c\in D$ fix an arbitrary shift $z_c$, with $z_0\in A_x$. Sample $a,c$ independently and uniformly from the **distinct values** of $A_x,D$. Then

~~~math
        \boxed{\displaystyle
          e^{-b}\le\Pr(ca+z_c\in A_x)
                          \le\exp(-b+O(EQ)).}                         \tag{13}
~~~

In particular it holds simultaneously for all subsets containing zero of the adjacent signed intersection $C$. The lower bound just uses zero. The upper bound remains valid with independent maximizing choices for each nonzero multiplier, or after dropping the contribution from zero.

Indeed let $`N_c=\max_z\#\{a\in A_x:ca+z\in A_x\}`$. For $c\ne0$ take an intersection $B=A_x\cap(cA_x+z)$ of size $N_c$. The injection underlying the Ruzsa triangle inequality gives

~~~math
        |A_x+cA_x|\,N_c
          \le |A_x-B|\,|B+cA_x|\le |A_x-A_x|\,|A_x+A_x|.
~~~

To see the injection choose one pair for each total and subtract and add the same element of $B$ to its two entries. The second bound uses $B\subseteq cA_x+z$ in the last factor. Thus for every $c$, including $c=0$ separately, we have

~~~math
                        N_c/|A_x|\le \exp(-U_2(c)+O(EQ))
~~~

by complementation and the digit bound. Partition the slopes below $Q-C_0 E Q$ into unit intervals by $U_2(c)$ and use (11) on each, choosing $C_0$ sufficiently large. Their total contribution to $\sum_{c\in D} N_c/|A_x|$ is at most $(1+Q)\exp(O(EQ))$. The remaining contribution is at most $\exp(b-Q+O(EQ))$. Here $\ln(1+Q)\ll EQ$ by $Q\gg V$ from (3) of the all-ideals estimate. This proves (13).

### A sufficient lower bound in the prime cycle

Use $n=2^j$ and the same minimizing experiment. With $D=C$ and all $z_c=0$, write $P_j$ for the probability in (13). Put $u_j=\ln(|3A_x|/|A_x|)$ and

~~~math
                    W_j=\frac{[-\ln P_j-2u_j]_+}{S}.
~~~

Uniform exponential growth is equivalent to boundedness of $\sum_j W_j z^j$ as $z$ increases to one. In fact $0\le W_j\le Q/S$ at every width by the zero multiplier and the upper shared-return injection. At positive limiting rate $\sum Q/S$ converges by concatenation. Under failure of uniform growth we have

~~~math
                W_j=(1+O(E))Q/S
~~~

by (13) and $u_j=O(EQ)$. The [two-block comparison (2)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) gives divergence with the same leading term for the two positive series, by splitting off finitely many initial terms.

A stronger sufficient condition would be the existence of an absolute $\delta>0$ and a summable nonnegative sequence $\epsilon_j$ such that at every sufficiently late index

~~~math
                   P_j\ge |C|^{-1+\delta}\exp(-\epsilon_j S).         \tag{14}
~~~

Indeed (13) would force $\delta Q\le O(EQ)+\epsilon_j S$ along a vanishing rate, implying convergence. In (14) one can allow the shifts to be chosen for each multiplier, keeping $z_0\in A_x$. Thus even an incidence lower bound saving a fixed fraction of the exponent over the contribution from zero, up to summable relative costs, would suffice. Establishing such a lower bound remains open.

## Retaining the leading coefficient of the ordinary Abel series

There is a choice of multipliers in (13) which recovers the leading coefficient of the series of logarithmic decreases itself. Take the minimizing experiment at **every integer width** $w$, and set

~~~math
     D_w=\bigcap_{i=0}^w x^i(A_x-A_x),\qquad
         M(w)=\ln|D_w|,\quad u(w)=\ln(|3A_x|/|A_x|).
~~~

Use $P(w)$ for the probability in (13) with this $D_w$, with zero shifts or any maximizing translations. Use $S(w),s(w),Q(w),V(w),E(w)$ computed at the same winning pair, and set $T_j=V(2^j)$. Define

~~~math
     B'_j=\sum_{2^j\le w<2^{j+1}}
                  \frac{[-\ln P(w)-2u(w)]_+}{w S(w)}.
~~~

As the radius tends to one the positive series $\sum B'_j z^j$ is bounded if and only if uniform exponential growth holds. Under failure of growth it is asymptotic to $\sum_j\ln(s(2^j)/s(2^{j+1}))z^j$, and

~~~math
       \boxed{\displaystyle
        \sum_{j=j_0}^N B'_j =
          T_{N+1}+O\left(1+\sqrt{T_{N+1}\ln(2+T_{N+1})}\right).}       \tag{15}
~~~

Indeed (13) applies since $D_w$ lies in the adjacent signed intersection. Always $-\ln P(w)\le M(w)$ by the zero multiplier. Thus positive limiting rate gives convergence by the [one-word estimate (2)](a-single-common-signed-value-at-every-start-of-one-word.md#the-count-at-one-width). When $s(2^j)\to0$ apply the same estimate and (13). The additional error in a late band is at most an absolute multiple of

~~~math
      \frac{\ln(2+T_j)}{1+T_j}
             \sum_{2^j\le w<2^{j+1}}\frac{Q(w)}{w S(w)}
        \ll \frac{\ln(2+T_j)}{1+T_j}\left(T_{j+3}-T_{j-1}\right).
~~~

For the last inequality we have $Q(w)\le2w(s(w)-s(2w))$. The [positive intercept estimate (3)](ordinary-decreases-persist-at-every-later-width.md#two-estimates-at-a-single-unit) implies $s(w)\le s(2^{j-1})$ and $s(2w)\ge s(2^{j+3})$ by comparison with separated endpoints. Also $V(w)=T_j+O(1)$ by containment. The error sum through $N$ is $O(1+\ln^2(2+T_{N+1}))$ by integration, since the $T_j$ are nondecreasing with increments bounded by $\ln 2$. This fits inside (15), and Abel summation proves the series comparison.

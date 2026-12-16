# One half at three powers and the ordinary subset sums at the original multiplier

For an odd prime $p$ put $n=\lceil\log_2p\rceil$. Write $S_m(y)$ for all ordinary subset sums of $1,y,\ldots,y^{m-1}$ in $\mathbb F_p$. Its $K$-fold sumset $K S_m(y)$ allows every integer digit from zero through $K$. In every set below the prescribed target is the same residue $h=2^{-1}\bmod p$.

Choose either $L=n^4$ or $L=\lceil e^{\sqrt n}\rceil$. Let $K=K(n)$ be any positive integer function tending to infinity with $\ln K=o(\ln n)$. For example, $K=\lceil\ln\ln(3n)\rceil$ works. At multipliers of order at least $n$ consider the implication

~~~math
 h\in K S_n(x^{10})\quad\Longrightarrow\quad
 h\in L S_n(x^2)\ \cup\ L S_n(x^5).                              \tag{1}
~~~

Every nontorsion algebraic unit has Mahler measure at least $2^{1/5}$ **if and only if** (1) holds for every such multiplier at every sufficiently large prime. The equivalence also holds on a set of primes of relative density one. A unit below the threshold gives failures on a positive proportion of primes in every sufficiently large dyadic interval, already with a fixed cap at the tenth power that can depend on the unit.

The ordinary subset sums at the *original* $x$ grow exponentially at **every** failure of (1). Put $I(s)=u\operatorname{arctanh}(u)-s$, with $u=\sqrt{1-e^{-2s}}$. Uniformly as $p\to\infty$,

~~~math
 \frac{\ln|S_n(x)|}{n}\ge
 \begin{cases}
 I(3\ln2/35)-o(1) & L=n^4,\\
 I(\ln2/10)-o(1) & L=\lceil e^{\sqrt n}\rceil .
 \end{cases}                                                        \tag{2}
~~~

The same bounds hold for $-n^{-1}\ln \max_z\Pr(\sum_{i<n}\epsilon_i x^i=z)$ with independent fair binary digits. In the second case the support bound is $p^{0.0955048\ldots-o(1)}$. The equivalence in (1) survives restricting attention further to $|S_n(x)|<p^{1/5}$. Thus at the larger cap it suffices to decide (1) in the explicit window $p^{0.09}\le |S_n(x)|<p^{1/5}$. The validity of (1) in that window remains open.

## A single word at the common power

Write $Q=\ln p$, $w=\ln L-\tfrac12\ln\ln(2n)-\ln10$, and $t=w-2\ln2$. Suppose the two sets on the right miss $h$. The inverse for missing residues supplies units $\beta,\gamma$ marking $x^2,x^5$ with $nH_i+t d_i<Q$ and $d_i\le Q/w$, where $d_i$ and $H_i$ denote degree and log measure. Its totient condition holds uniformly at orders at least $n$, since the two secondary orders are at least $n/5$ and their totients are $\gg n/\sqrt{\ln n}$. The discriminant comparison aligns their conjugates so $\delta=\beta^5=\gamma^2$. Its required bound $\ln(2Q/w)+14\ln2<w$ holds at both caps for large $n$. Up to this point only the two holes enter. [Extraction, the cube cutoff and discriminant comparison](two-missing-power-sumsets-and-coverage-at-their-common-power.md#a-nearly-linear-digit-cap-for-each-fixed-pair)

Allow the word at the tenth power to use $m\le n$ sites, and let $F$ be its digit polynomial. Write $D=[\mathbb Q(\delta):\mathbb Q]$ and $H_\delta=\ln M(\delta)$. The algebraic integer $2F(\delta)-1$ is nonzero since it is congruent to $-1$ modulo two. Its norm is divisible by $p$ because the minimal polynomial of $\delta$ marks $x^{10}$. Thus

~~~math
                  Q\le (m-1)H_\delta+D\ln(1+2mK).                     \tag{3}
~~~

Put $e=[\mathbb Q(\beta):\mathbb Q(\delta)]\le5$ and $f=[\mathbb Q(\gamma):\mathbb Q(\delta)]\le2$. If $e=5$, then $H_\delta=H_\beta$ and $D=d_\beta/5$. If $f=2$, then $H_\delta=H_\gamma$ and $D=d_\gamma/2$. Either gives a contradiction in (3) since $\ln(1+2nK)/2<t$ and the corresponding hole cost is strictly below $Q$. This is the step for which the earlier test used coverage of the whole field.

We now have $e<5$ and $f=1$. The field norm and Bézout construction gives a unit $\theta$ in $\mathbb Q(\delta)$ with $\theta^{10}=\delta$. For example $N(\beta)^5=\delta^e$ for the norm to this field. Since $5\nmid e$, a product of powers of $N(\beta)$ and $\delta$ is a fifth root of $\delta$ in the field. Combining it with the square root $\gamma$ yields the tenth root. With $H=\ln M(\theta)$,

~~~math
       H_\delta=10H,\qquad 5nH+tD<Q,\qquad 2enH+teD<Q.               \tag{4}
~~~

In particular $0<H<\ln2/5$. For the original multiplier take $\eta=\gamma/\beta^2$, so $\eta^2=\beta$ and $\eta^5=\gamma$. Its log measure is $eH$ and its degree is $eD$. It reduces to $x$ at a prime above $p$. Indeed $\delta$ has discriminant of logarithm at most $D(\ln D+4\ln2)<Q$, so the restriction of the place marking $\beta$ at $x^2$ to $\mathbb Q(\delta)$ also marks $\gamma$ at $x^5$. This argument needs the two strict field-degree conclusions just proved. [Compatibility at the original residue](the-square-and-fifth-power-coverage-test-at-bounded-and-divisible-orders.md#lifting-the-original-multiplier)

Every ordinary binary difference at $\eta$ that is nonzero has log absolute norm at most $(n-1)eH+eD\ln n<Q$ by (4). Therefore reduction preserves the full partition of the binary words at $x$, including multiplicities. The native largest-atom bound gives a probability at most $e^{-nI(eH)}$ for each sum, with $I$ increasing. [Native binary word estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For $m=n$, (3) gives $Q\le10nH+D(1+o(1))\ln n$. At $L=n^4$ substitute $D<(Q-5nH)/t$, where $t\sim4\ln n$. It follows that $H\ge3\ln2/35-o(1)$. At $L=\lceil e^{\sqrt n}\rceil$, $D=O(\sqrt n)$ and the last term is $o(n)$, giving $H\ge\ln2/10-o(1)$. This proves (2).

There is a distinction between a half-word and its reverse direction. **At a failure, no one common word $F$ can hit $h$ at both $x^{10}$ and $x^{-10}$.** The unit $\theta$ is reciprocal by Smyth's bound and $\gamma=\pm\theta^5$, since $\gamma^2=\theta^{10}$. The minimal polynomial of $\gamma$ therefore has both $x^5$ and $x^{-5}$ as roots modulo $p$. They are distinct for the stated orders when $n>10$. If $F$ hit both targets, multiplication by $2F(T^2)-1$ in the integral power order of $\gamma$ would have rank defect at least two modulo $p$ by evaluation at these two roots. Its nonzero determinant would be divisible by $p^2$. But its log absolute value is at most $2(n-1)H_\gamma+D\ln(1+2nK)<2Q$ by the fifth-power hole. This proves the claim for all such words without counting them.

The factorization of $2F-1$ gives a separate sufficient condition for the target to occur at $x^5$. If it is missing there, some irreducible factor $R$ of $2F-1$ marking $x^{10}$ must satisfy

~~~math
 \deg R\ge (c-o(1))\frac{n}{\ln n},\qquad
 c=\begin{cases}3\ln2/4 & L=n^4,\\ \ln2 & L=\lceil e^{\sqrt n}\rceil.\end{cases}
~~~

In fact this holds for every marked factor. The odd constant coefficient of $2F-1$ has magnitude at most $2K+1<p$, so its content does not absorb $p$ and a marked factor exists. Use the fifth-power hole alone to obtain $\gamma$ as above, and let $P$ be the minimal polynomial of $\gamma^2$. Its degree $d$ is at most $Q/w$, and $\ln M(P)<2\ln2$. We have $P\ne R$, since $2F(\gamma^2)-1$ is nonzero. The resultant of $P,R$ is divisible by $p$. The integral discriminants of $P$ and $R$ are nonzero, so $p^2\le|\operatorname{disc}(PR)|$. For $s=d+\deg R$, Hadamard's inequality on the Vandermonde matrix gives $\ln|\operatorname{disc}(PR)|\le s\ln s+2(s-1)\ln M(PR)$, including when $R$ is nonmonic. Here $s\le 2n$ and $M(R)\le M(2F-1)\le \|2F-1\|_2\le (2K+1)\sqrt n$ by Jensen and Parseval. Consequently $s\ge(\ln2-o(1))n/\ln n$. Subtracting $Q/w$ gives the asserted constants.

## Why a fixed digit cap suffices for each smaller unit

Start from any nontorsion unit of measure below $2^{1/5}$. Take its relative norm to a field generated by a positive power of least degree. This gives a unit of no larger measure whose positive powers all generate that field. Raise it to the first positive power whose log measure exceeds $\ln2/10$. Its log measure $H$ satisfies

~~~math
                       \ln2/10<H<\ln2/5.
~~~

Indeed no positive power of the Mahler measure of a monic unit polynomial equals two. The measure itself is an algebraic unit, as is seen by multiplying its exterior roots up to sign. If the starting log measure is below $\ln2/10$, the last step overshoots by less than $\ln2/10$. Denote the resulting unit by $\alpha$. [Power-field descent](two-missing-power-sumsets-and-coverage-at-their-common-power.md#producing-the-three-observations-from-a-smaller-unit)

At a scalar reduction $x$ of $\alpha$, a representation of $h$ at $x^j$, $j=2,5$, would force $p$ to divide a nonzero norm of log magnitude at most $(n-1)jH+d\ln(1+2nL)$, with $d=\deg\alpha$ fixed. This is less than $Q$ eventually for either cap. The native count also gives $\ln|S_n(x)|\le nH+O_\alpha(\ln n)$, hence $|S_n(x)|<p^{1/5}$ there.

At $z=\alpha^{10}$ take its minimal polynomial $P$ and the fixed cap $K_0=\|P\|_1-1$. Every residue at every sufficiently large scalar reduction of $z$ is represented with this cap at width $n$. To verify the fixed constant, put $s=\|P\|_1$ and use the real coefficient interval $[K_0/2-1/4,K_0/2+1/4]$. In embedding space, divide each expanding coordinate by $|\sigma z|^n$. The evaluations of this box contain a translate of a ball of fixed positive radius. The first $d$ columns of the embedding matrix span and give a product of small intervals and disks before scaling. Use those columns for the nonexpanding coordinates and the last $d$ columns for the expanding coordinates. The two blocks are disjoint at large $n$ and the rotation factors at complex places preserve disks.

The kernel of the reduction on $\mathbb Z[z]$ has scaled covolume $c_P p e^{-10nH}$. Every nonzero element in the kernel has integral norm divisible by $p$, so its scaled Euclidean length is at least $(p e^{-10nH})^{1/d}$. Minkowski's second theorem gives a covering radius $O_P((p e^{-10nH})^{1/d})$ by taking $d$ independent short kernel vectors. This tends to zero since $10H>\ln2$. Every coset therefore has an order point in the inner box. Divide its real representing word by the monic $P$. The remainder is integral since the represented point belongs to the power order. Round only the quotient coefficients to integers. The resulting word has the same value and each coordinate changes by at most $s/2$, so its integral digits lie in $[-3/4,K_0+3/4]\cap\mathbb Z=[0,K_0]\cap\mathbb Z$. [Reduction lattice and rounding](which-finite-list-governs-a-digit-sumset-at-exponential-alphabet-size.md#exact-coverage-at-the-cap)

For large $p$ the prescribed $K(n)$ exceeds $K_0$. Completely split primes supply a positive proportion in each large dyad. Removing the primes dividing the norms of $\alpha^j-1$ for $j\le n$ costs only polynomially many primes in $n$ on that dyad. The remaining scalar marks have order at least $n$. This proves the converse of (1), including its density and support restrictions.

## How far a half-word must extend

Take $L=n^4$ and keep a subpower cap $K=n^{o(1)}$. At every sufficiently large prime and every eligible $x$ with the two prescribed misses, a word at $x^{10}$ hitting $h$ must have width

~~~math
       m\ge \frac n2+
        \left(\frac{3}{\ln2\,\ln3}-o(1)\right)\ln n\,\ln\ln n.        \tag{5}
~~~

The elementary inclusion into digits at $x^5$ already excludes $2(m-1)<n$. For the extra term, we may assume $m-n/2=O(\ln n\ln\ln n)$ by passing to any sequence with bounded normalized excess. Equations (3) and (4) imply

~~~math
   (10(m-1)-5n)H>(t-\ln(1+2mK))D=(3-o(1))D\ln n .
~~~

Since $H<\ln2/5$, this gives $D=O(\ln\ln n)$. Returning to (3) with $Q>(n-1)\ln2$ yields $0<\ln2-5H=O(\ln n\ln\ln n/n)$. The unit $\theta$ is reciprocal by Smyth's nonreciprocal bound. Its conjugates form $D/2$ reciprocal pairs. Every conjugate of $U=M(\theta)$ is, up to a fixed sign, a product choosing at most one member of each pair, hence has modulus at most $U$ and $[\mathbb Q(U):\mathbb Q]\le3^{D/2}$. The nonzero integer norm of $2-U^5$ and $U^5<2$ give $|2-U^5|\ge4^{1-3^{D/2}}$. Comparing with the upper bound on $\ln2-5H$ gives $D\ge (2/\ln3)(\ln\ln n-O(1))$. Substitution in the strict inequality proves (5). [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

An improvement of (5) to $(1/2+\epsilon)n$ for any fixed $0<\epsilon<1/2$ would give a positive measure gap. More precisely, suppose words through $m=\lfloor cn\rfloor$ are excluded whenever the two subsidiary sets miss $h$, for fixed $1/2<c\le1$ and $K(n)\to\infty$. Then every nontorsion unit has log measure at least $(\ln2/5)(1-1/(2c))$. Otherwise, after norm descent, take the first power with $H>(\ln2)/(10c)$. Its log measure is still below $\ln2/5$ by the assumed starting bound. The preceding converse applies at the shorter common width because $10mH-Q\to+\infty$ linearly in $n$, while both other words still miss $h$. This contradicts the exclusion. Thus the open step can be stated entirely as a linear saving in the number of sites needed for this one binary-digit-sum target with repetitions.

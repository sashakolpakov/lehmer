# When many powers have algebraic representatives of small height

Let $p$ be a prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Fix $0<\delta\le1$ and a positive integer $D$. Choose any $b\in\mathbb F_p^\times$. Suppose that for a set $I\subseteq\{0,\ldots,n-1\}$ with $|I|\ge\delta n$, each $bx^i$ is the reduction of a nonzero algebraic number $a_i$ of degree at most $D$ and absolute logarithmic Weil height at most $H$. The numbers and their chosen primes above $p$ may vary with $i$.

There are constants $c_0>0$ absolute and $c_{D,\delta}>0$ for which, at every sufficiently large eligible prime,

~~~math
 D^4 H\le c_0\delta^2\ln p
 \quad\Longrightarrow\quad
 \left|\left\{\sum_{i=0}^{n-1}\epsilon_i x^i :\epsilon_i\in\{0,1\}\right\}\right|
       \ge e^{c_{D,\delta}n}.                                      \tag{1}
~~~

If all the representatives belong to one field of degree at most $D$ and reduce at the same prime, $D H\le c_0\delta^2\ln p$ suffices. The proof identifies a gap $1\le s\le 2/\delta$ and an algebraic representative $w$ of $x^s$, of degree at most $D^2$, such that

~~~math
 (a_j/a_i)^s=w^{j-i}\quad(i,j\in I),\qquad
 h(w)\le \frac{2sH}{|I|-1}.                                        \tag{2}
~~~

In particular the target $w$ belongs to a finite list independent of $p$, even though the permitted height $H$ grows proportionally to $\ln p$. The one-return estimate for an unrestricted rational target depends on its height. [One moving rational target](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#separating-a-power-return)

## Joining the local ratios

Realize the chosen representatives in $\overline{\mathbb Q}_p$ at their given reductions. Write $B=D^4$, or $B=D$ in the common-field case. Every comparison of four representatives lies in a number field of degree at most $B$. If a nonzero number $z$ in such a field reduces to $1$ and $z\ne1$, the product formula gives $\ln p\le B h(z-1)\le B(h(z)+\ln2)$. Indeed the numerator ideal of $z-1$ has a prime divisor of norm at least $p$, whose log norm is bounded by the field degree times $h(1/(z-1))=h(z-1)$.

Put $M=|I|$. For large $p$, two consecutive selected positions have a gap $s\le (n-1)/(M-1)\le2/\delta$. Choose such a pair $u,u+s$ and put $w=a_{u+s}/a_u$, so $h(w)\le2H$. We may assume $w$ is nontorsion for all sufficiently large $p$. Its degree is bounded by $D^2$, while its reduction has order at least $n/s$. There are only finitely many roots of unity of bounded degree. Set

~~~math
 L=\frac{\ln p}{B}-\ln 2-2sH.
~~~

For $L>0$, every successive selected gap $j-i<L/h(w)$ satisfies $(a_j/a_i)^s=w^{j-i}$. In fact the quotient of the two proposed sides reduces to one and has height at most $2sH+(j-i)h(w)$. Split $I$ into blocks at gaps at least $L/h(w)$. There are at most $1+nh(w)/L$ blocks. Within each block the adjacent identities multiply, so its span is at most $2sH/h(w)$ by $h(w^t)=t h(w)$. Consequently

~~~math
 M\le(1+nh(w)/L)(1+2sH/h(w)).                                      \tag{3}
~~~

Take, for example, $c_0=1/200$. For sufficiently large $p$ we have $L\ge(\ln p)/(2B)$ and $(2+2s)H/L\le\delta/8$. If $nh(w)\ge L$, (3) would give

~~~math
 M/n\le 2\,(h(w)+2sH)/L\le\delta/4,
~~~

which contradicts the choice of $I$. Hence $L/h(w)>n$ and every position lies in a single block. Its first and last points are at distance at least $M-1$, yielding (2). In bounding $(2+2s)H/L$ we used $s\le2/\delta$, $\delta\le1$ and $2(2+4/\delta)\delta^2/200\le\delta/8$.

For sets with bounded consecutive gaps there is a less restrictive height allowance. If their largest gap is $G$ and $B(\ln2+2(s+G)H)<\ln p$, the same argument joins every gap immediately and gives (2). For example, for $I=\{0,\ldots,n-1\}$ in a common field the sufficient threshold is $D(4H+\ln2)<\ln p$. This version includes the reductions of a fixed noncyclotomic unit $u$ with $\ln M(u)<(\ln2)/2$ at unramified degree-one primes of sufficiently large multiplicative order. Use the representatives $u^{i-\lfloor(n-1)/2\rfloor}$ and take $D=[\mathbb Q(u):\mathbb Q]$. Their largest $D h$ is at most $n\ln M(u)/2$.

## A bounded-height return supplies binary sums

By (2), $w$ has bounded degree and bounded height in terms of $D,\delta$ alone. These conditions give a finite list by Northcott's theorem, or by bounding the integer coefficients of the primitive minimal polynomial in terms of its degree and Mahler measure. Each nontorsion $w$ on the list has a place with $|w|_v>1$ by the product formula and Kronecker's theorem. At an archimedean such place choose a fixed $q\ge1$ with $|w^q|_v\ge2$. At a nonarchimedean such place take $q=1$. A nonzero signed polynomial $F\in\{-1,0,1\}[T]$ cannot vanish at $w^q$, since its largest power dominates the sum of the lower powers in the archimedean case and is the unique term of largest norm in the nonarchimedean case.

Let $d=[\mathbb Q(w):\mathbb Q]$. If $F$ has degree less than $t$, the usual height bound gives $h(F(w^q))\le \ln t+tq h(w)$. If its reduction vanished at the chosen prime, the numerator argument above would imply $\ln p\le d(\ln t+tq h(w))$. Choose $t=\lfloor\eta n\rfloor$ with fixed $\eta>0$ small enough that this fails for all large $p$ and $sq(t-1)<n$. The choices of $w$ and $s$ range over finite sets, so a common $\eta$ works. The $t$ original sites with exponents $0,sq,\ldots,(t-1)sq$ therefore have $2^t$ distinct sums. This proves (1).

A slow multiplier has a lift of small Mahler measure in a field whose degree may grow. Centered powers of that lift already supply representatives of small degree times height in its own field. A uniform bound for these degrees, or a construction of representatives in other fields of bounded degree, would be additional arithmetic input. [Observed-atom inverse and degree bounds](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

## Lifting an entire orbit after an unknown projective change of coordinates

Fix $D\ge1$ and $0<\delta\le1$. Let $w$ tend to infinity with $w\le\operatorname{ord}_p(x)$. Suppose a single $\Phi\in\mathrm{PGL}_2(\mathbb F_p)$ has the following property. On a set $I\subset[0,w)$ of at least $\delta w$ integer positions, the points $\Phi(x^i)$ admit specified lifts $a_i\in\mathbb P^1(\overline{\mathbb Q})$ of degrees at most $D$ and absolute logarithmic heights at most $H$. Use the specified embeddings in $\overline{\mathbb Q}_p$ for the reductions. The projectivity can be chosen after observing all the powers. In particular $\Phi$ can have coefficients of unrestricted size modulo $p$.

There are constants $\eta>0$ and $C$ depending only on $D,\delta$ such that $H+1\le\eta\ln p$ implies the following at every sufficiently large width. There is a nontorsion algebraic number $\beta$ reducing to $x$, with
~~~math
             [\mathbb Q(\beta):\mathbb Q]\le C,\qquad
             w h(\beta)\le C(H+1).                                      \tag{4}
~~~
For some $i_0\in I$ and a single projectivity $\Psi$ in characteristic zero, **all the originally specified lifts** satisfy
~~~math
                        a_i=\Psi(\beta^{i-i_0})\qquad(i\in I).           \tag{5}
~~~
One can take $h(\Psi)\le C(H+1)$ and its field of definition of degree at most $C$. Here $h(\Psi)$ is the projective height of its four matrix entries. The previous projective intersection test treats rational coordinates or one modular cross ratio. Here the prescribed points may lie in different number fields, and the conclusion recovers one orbit with those precise points. [Earlier rational projective tests](../2026-12-09/when-projectively-compressed-powers-force-binary-growth-at-the-original-multiplier.md)

Use the homogeneous bracket $[a,b]$ for the determinant of two projective points. For four selected positions $i<j<k<l$, put
~~~math
 \lambda=\frac{[a_k,a_i][a_l,a_j]}{[a_l,a_i][a_k,a_j]},\qquad
 F(T)=T^{-i-j}\big((T^k-T^i)(T^l-T^j)-\lambda(T^l-T^i)(T^k-T^j)\big).
~~~
The four reductions are distinct. Thus $\lambda$ and $1-\lambda$ are local units, and cross-ratio invariance gives $F(x)=0$ after reduction. The field degree of $\lambda$ is at most $D^4$. The numerator and denominator of its cross ratio are multihomogeneous of degree one in each point, with archimedean coefficient one-norm at most four. Hence $h(\lambda)\le4H+\ln4$.

The leading coefficient of $F$ is $1-\lambda$, its constant coefficient is also $1-\lambda$, and the next term is exactly $k-j$ exponents below the leading term. Before subtracting $i+j$ from the exponents, these first two degrees are $l+k$ and $l+j$, with respective coefficients $1-\lambda$ and $\lambda$. Put $A=4H+\ln32$. At any nonzero root $\beta$ of $F$ the leading term, compared with all remaining terms at the places with $|\beta|>1$, gives
~~~math
                          (k-j)h(\beta)\le h(\lambda)+\ln8\le A.          \tag{6}
~~~
Indeed at a nonarchimedean place the coefficient bound divided by the absolute value of the leading coefficient is $\max(1,|\lambda|)/|1-\lambda|$. At an archimedean place one may insert the factor eight, since the coefficient one-norm is at most $4(1+|\lambda|)$. These bounds are at least one even at the omitted places. The product formula for $1-\lambda$ proves (6). The same local bounds before dividing by $|1-\lambda|$ give $h(F(z))\le A+2(l-i)h(z)$ for any algebraic $z$.

Choose $L=\lceil8/\delta\rceil$. For large $w$ some block of $L$ consecutive positions, allowing a shorter last block, contains four hits. Otherwise the at most $w/L+1$ blocks would contain fewer than $\delta w$ hits in total. Use this quadruple to choose a root $\beta$ of its polynomial $F$ reducing to $x$. Such a root exists since $F/(1-\lambda)$ is locally integral and monic, its reduction vanishes at $x$, and its factorization into roots can be reduced in $\overline{\mathbb Q}_p$. Then $d=[\mathbb Q(\beta):\mathbb Q]\le 2LD^4$ and $h(\beta)\le A$. The possible orders of roots of unity of this bounded degree are bounded, whereas the reduction of $\beta$ has order at least $w$. Thus $h(\beta)>0$ at sufficiently large $w$.

Set $B=2LD^8$ and take $\eta=\delta/(1024B)$, so $BA\le\delta\ln p/256$. Divide the window into blocks of length
~~~math
                  T=\min\!\left(w,\left\lfloor\frac{\ln p}{8Bh(\beta)}
                                                    \right\rfloor\right).
~~~
The quantity inside the floor is at least two. For any four hits in the same block, $F(\beta)$ reduces to zero and belongs to a field of degree at most $B$. If nonzero it would satisfy $\ln p\le B h(F(\beta))\le B(A+2Th(\beta))<\ln p$, by the numerator-ideal bound. Thus (6) holds with this **same** $\beta$ for every quadruple in a block. If a block contains at least four hits, take its first, second, penultimate and last. The middle two are separated by at least the number of hits minus three. It follows that each block has at most $3+A/h(\beta)$ hits. There are at most $1+16wBh(\beta)/\ln p$ blocks, also when $T=w$. Therefore
~~~math
 \delta w\le 3+\frac{A}{h(\beta)}
                +\frac{16wB}{\ln p}\big(3h(\beta)+A\big)
           \le 3+\frac{A}{h(\beta)}+\frac{\delta w}{4}.
~~~
For $w\ge12/\delta$ this gives $wh(\beta)\le2A/\delta$, proving (4).

Now $B(A+2wh(\beta))\le BA(1+4/\delta)<\ln p$. The same numerator-ideal argument makes $F(\beta)=0$ for every quadruple in the **whole** window. Choose the first three positions of the initial quadruple, write $i_0$ for the first, and let $\Psi$ carry their respective points $\beta^{i-i_0}$ to $a_i$. The source points are distinct since $\beta$ is nontorsion. Reordering a quadruple transforms both cross ratios by the same fractional linear map. Equality of the ordered cross ratios therefore fixes the image of every remaining point and proves (5).

For the stated bounds on $\Psi$, the map taking an ordered triple $a,b,c$ to $0,\infty,1$ is $z\mapsto([z,a][c,b]:[z,b][c,a])$. Its matrix has projective height at most $h(a)+h(b)+h(c)+\ln2$. Inversion preserves that height, and composition costs at most the sum of the heights plus $\ln2$. Thus $h(\Psi)\le3H+2Lh(\beta)+3\ln2$, and its field of definition has degree at most $dD^3$.

In particular fix any $A<\infty$ and allow $H\le Aw$ in addition to the preceding height cap. The original multiplier now reduces one of **finitely many algebraic numbers** independent of $p,w,\Phi$, by (4) and Northcott finiteness. At the natural binary width $n=\lceil\log_2p\rceil$, every one of these multipliers has $Y_n(x)\ge2^{c n}$ for some $c=c(D,\delta,A)>0$. This remains true when the observations occur in a much shorter window $w\to\infty$. For instance, split projective orbits that have a positive fraction of rational representatives with numerators and denominators of size at most $e^{Aw}$ at widths $w=o(\ln p)$ satisfy the criterion at every sufficiently large prime.

In fact **each mask** $J\subseteq[0,n)$ of original positions has at least $2^{c'|J|}$ distinct binary sums. To see this, take the fixed stride $q$ for a source $\beta$ as in the preceding section, at which all signed differences are nonzero. For some fixed $a>0$ with $qa<1$, the norm estimate there makes the first $\lfloor an\rfloor$ positions on that stride dissociated after reduction. Multiplication by powers of $x$ preserves dissociation. Partition each residue class modulo $q$ in the first $n$ positions into consecutive pieces of at most $\lfloor an\rfloor$ sites. This yields a bounded number of dissociated pieces covering the whole interval. One contains a fixed fraction of $J$. The constants can be chosen uniformly on the finite list. The largest atom for independent fair digits on $J$ is at most $2^{-c'|J|}$ by conditioning on its remaining digits.

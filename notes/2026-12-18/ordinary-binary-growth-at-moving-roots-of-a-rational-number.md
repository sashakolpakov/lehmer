# Ordinary binary growth at moving roots of a rational number

Let $A>B\ge1$ be coprime integers, $`\sigma\in\{-1,1\}`$ and $j\ge1$. Suppose $BT^j-\sigma A$ is irreducible over the rationals. Let $p\nmid AB$ be any prime, and let $x\in\mathbb F_p^\times$ satisfy $Bx^j=\sigma A$. For $n\ge1$, write $E_n(x)$ for minus the natural logarithm of the largest atom of $\sum_{i=0}^{n-1}\epsilon_i x^i$ with independent fair binary digits. Then

~~~math
 E_n(x)\ge
 \min\!\big\{n,\lfloor\log_A p\rfloor\big\}\ln2
       -j\ln\frac{18A^2}{A-B}.
 \tag{1}
~~~

The ordinary support has size at least $\exp E_n(x)$. The same estimate holds if $x^{-j}=\sigma A/B$, since reversing the digits multiplies the endpoint at $x^{-1}$ by $x^{n-1}$. For a reducible binomial the result below preserves the main term with a larger constant depending only on $A,B$. Thus **every fixed rational target** of absolute value different from zero and one, written up to sign and inversion as $A/B$, has at least $p^{\ln2/\ln A-o(1)}$ ordinary sums at natural width whenever $j=o(\ln p)$.

For example, $2T^j\mp3$ is Eisenstein at three for every $j$. At natural width $n=\lceil\log_2p\rceil$, all roots of $x^{\pm j}=\pm3/2$ have at least $p^{\ln2/\ln3-o(1)}$ ordinary subset sums whenever $j=o(n)$. For $j\le n/20$, (1) gives $E_n(x)>n/6$ at all sufficiently large primes, because $(\ln2)^2/\ln3-(\ln162)/20>1/6$. The older general rational-return estimate gives a positive rate for every fixed rational target and every $j=O(n)$. For targets of absolute value two the earlier estimate already has the optimal main term. Here the explicit exponent uses each residue class of positions modulo $j$ and allows a denominator $B>1$. [General rational-return estimate](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md) · [Moving roots of two](../../research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md)

## The evaluation lattice

Write $V=\mathbb Q[T]/(T^j-\sigma A/B)$ in the power basis, viewed in the Euclidean coordinate space $\mathbb R^j$. Let

~~~math
 \Lambda=\{v\in\mathbb Z^j:\sum_{r=0}^{j-1}v_r x^r=0\bmod p\}.
~~~

It has covolume $p$, since the constant coordinate gives all residues. For $0\le k<j$ let $U_k$ multiply by $BT^k$ in $V$. These are integer matrices, each column having exactly one nonzero entry equal to $B$ or $\sigma A$. Their nonzero entries occupy different rows. Thus $`\|U_k\|_{\mathrm{op}}\le A`$ and $U_k\Lambda\subseteq\Lambda$. For any nonzero rational subspace $W\subseteq V$, the spaces $U_kW$ span $V$. Indeed, for $0\ne w\in W$, multiplication by $w$ in the field $V$ takes the power basis to a basis.

We show that $A p^{-1/j}\Lambda$ is weakly stable, meaning that every positive-rank sublattice has covolume at least one in its span. Let $s$ be the minimum of $`(\ln\det L)/\mathop{\mathrm{rank}}L`$ over nonzero sublattices $L\subseteq\Lambda$. The minimum exists by discreteness of each exterior power. Choose a minimizing lattice $L$ of rank $r$. Every rank-$`h`$ orthogonal quotient of $L$ by a primitive kernel has determinant at most $e^{hs}$, because the kernel has determinant at least $e^{(r-h)s}$ and $\det L=e^{rs}$.

Starting with the zero subspace, successively adjoin the spans of $U_kL$. At each step take the full intersection of the resulting subspace with $\Lambda$. If the dimension rises by $h$, projection of $U_kL$ onto the orthogonal complement of the previous span has rank $h$ and determinant at most $A^h e^{hs}$. This follows by applying the projected $U_k$ to the quotient of $L$ by its primitive kernel. The new saturated lattice projects onto a lattice containing that image with finite index. Consequently the covolume of the saturated lattice grows by a factor at most $A^he^{hs}$. These steps reach dimension $j$, giving $p\le A^j e^{js}$. The claimed weak stability follows. The use of all the matrices $BT^k$ pays for the denominator once in the bound on $s$.

## Counting the binary words

Set $N=\min(n,\lfloor\log_A p\rfloor)$. If $N=0$, (1) is immediate. Otherwise put $k=\lfloor(N-1)/j\rfloor$. Multiply the binary sum through width $N$ by $B^k$ and collect positions $r+h j$ for each $0\le r<j$. The resulting integer coordinate is

~~~math
 v_r=\sum_{h:\,r+hj\lt N}\epsilon_{r+hj}(\sigma A)^h B^{k-h},
 \qquad h\ge0.
~~~

These vectors distinguish all $2^N$ words over the integers. In a nonzero difference within one coordinate, divide out the signed power of $A$ at its least differing index and reduce modulo $A$. The remaining lowest term is $\pm B^{k-h}$, which is coprime to $A$. Evaluation modulo $p$ gives the scaled ordinary endpoint. The width of the interval of possible values of each $v_r$ is at most

~~~math
 \sum_{h=0}^k A^h B^{k-h}\le \frac{A}{A-B}A^k
 \le \frac{A}{A-B}p^{1/j}.
~~~

After scaling by $A p^{-1/j}$, the coordinate box lies in a translated Euclidean ball of radius $z\sqrt j$, where $z=A^2/(2(A-B))$. Each endpoint fiber lies in a single translate of the scaled weakly stable lattice. For any weakly stable lattice $L$ of rank $j$, its centered Gaussian sum at scale one is at most $(1-e^{-1/(2e)})^{-j}<7^j$. At scale $s\ge1$, Poisson summation bounds any translated Gaussian sum by $s^j$ times the centered scale-one sum. In a ball of radius $z\sqrt j$ the Gaussian centered there is at least $e^{-j/2}$ at scale $s=z\sqrt{2\pi}\ge1$. Hence the number of points per fiber is at most

~~~math
 (7\sqrt{2\pi e}\,z)^j\le\left(\frac{18A^2}{A-B}\right)^j .
~~~

Divide by $2^N$ for the maximal atom. Convolution with the remaining fair bits can only decrease it. This proves (1). [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/html/2610.29238v2#S4.SS4)

## Every fixed rational target

Write $A/B=r^e$ with $r>1$ rational and $e$ maximal. Equivalently, $e$ is the greatest common divisor of the nonzero prime valuations of $A/B$. For every positive $j$, choose any irreducible rational factor of the binomial whose primitive integral representative vanishes at $x$, and let $d$ be its degree. Then $E_n(x)\ge N\ln 2-j\ln C_{A,B}$, where $N=\min(n,\lfloor(j/d)\log_A p\rfloor)$ and

~~~math
 C_{A,B}=\max\left\{\frac{18A^2\sqrt{2e}}{A-B},\,2^{2e}A\right\}.
 \tag{2}
~~~

First we bound the coefficients of every primitive irreducible factor $P$ of $BT^j-\sigma A$, uniformly in $j$. Fix a complex root $\alpha$ of $P$, let $K=\mathbb Q(\zeta_{2j})$, and let $h=[K(\alpha):K]$. The extension is Galois, since every root of the binomial is $\alpha$ times a $`j`$th root of unity. The ratios $\gamma(\alpha)/\alpha$ for $`\gamma\in\mathop{\mathrm{Gal}}(K(\alpha)/K)`$ form the group $\mu_h$ of all $`h`$th roots of unity, with $h\mid j$. In particular $\alpha^h\in K$. Removing its phase, a $`2j`$th root of unity, gives $r^{eh/j}\in K$. Put $v=j/h$ and $k=v/\gcd(e,v)$. Bézout's identity gives $r^{1/k}\in K$.

The positive radical $r^{1/k}$ has degree exactly $k$. If its degree is $d_0$, the absolute norm equals $r^{d_0/k}$ since all its conjugates have modulus $r^{1/k}$. Rationality of the norm and primitivity of the valuations of $r$ force $k\mid d_0$, while $d_0\le k$. For $k>2$ the field generated by the positive radical is real with a nonreal conjugate, and so cannot be Galois. Every subfield of the abelian extension $K/\mathbb Q$ is Galois. Thus $k\le2$ and $j/h\le2e$.

The same group over $K$ multiplies every conjugate of $\alpha$ by all of $\mu_h$, since those conjugates differ from $\alpha$ by elements of $K$. The roots of $P$ come in complete $\mu_h$ orbits, hence $P(T)=f(T^h)$ with $\deg f\le2e$. By multiplicativity of Mahler measure and primitivity of the integer factors, $M(f)=M(P)\le A$. Expanding in the roots gives $`\|P\|_1=\|f\|_1\le 2^{2e}A=:L`$. Also $d=\deg P\ge h\ge j/(2e)$.

Now choose a factor $P$ whose reduction vanishes at $x$. In the space of polynomials of degree less than $j$, let $W$ be the rational subspace of multiples of $P$, and let $\Pi$ project orthogonally off its real span. Gauss's lemma shows that $W\cap\mathbb Z^j$ has basis $P,TP,\ldots,T^{j-d-1}P$, with empty basis for $d=j$. Hadamard's inequality bounds its covolume by $L^{j-d}$. The projection $\Pi\mathbb Z^j$ therefore has covolume at least $L^{-(j-d)}$, by the covolume product identity for a primitive kernel. Evaluation at $x$ descends to a surjection $\Pi\mathbb Z^j\to\mathbb F_p$, since every integer vector killed by $\Pi$ is an integer polynomial multiple of $P$. The kernel lattice $\Lambda'$ of the descended evaluation has covolume at least $pL^{-(j-d)}$.

Each $U_k$ preserves $W$, hence induces an endomorphism of $\Lambda'$ of norm at most $A$. The induced operators send every nonzero rational line to a spanning family in the quotient $\mathbb Q[T]/(P)$, which is a field. Applying the minimum-covolume argument there shows that

~~~math
 A p^{-1/d} L^{(j-d)/d}\Lambda'\quad\hbox{is weakly stable}.
~~~

Apply the lane construction at this possibly longer $N$. Its coordinate intervals now have length at most $(A/(A-B))p^{1/d}$ since $A^{N/j}\le p^{1/d}$. The $2^N$ binary words still give distinct projected vectors. A collision in the projection would give equality at $\alpha$ of the original digit polynomials, after dividing by $B^k$. After trimming, a nonzero binary difference has leading and constant coefficients $\pm1$, so all its nonzero roots are algebraic units. But $\alpha^j=\sigma A/B$ is a rational nonunit.

Projection contracts the original enclosing ball. After rescaling, its radius is at most $z'\sqrt d$, where

~~~math
 z'=\frac{A^2}{2(A-B)}\,L^{(j-d)/d}\sqrt{2e}.
~~~

Here the factor $p^{1/d}$ cancels the lattice scaling and $j/d\le2e$. The same Gaussian count bounds the number of binary words per fiber by

~~~math
 \left(\frac{18A^2\sqrt{2e}}{A-B}\right)^d L^{j-d}
 \le C_{A,B}^{\,j}.
~~~

Dividing by $2^N$ proves the entropy estimate with the constant in (2).

For fixed $A,B$ the earlier estimate for nonmonic averages of powers also gives the exponent $\ln2/\ln A$ for $j=o(n)$. The estimate here removes its logarithmic factor from the error per residue class of positions and increases the leading width by $j/d$ on a marked factor of smaller degree. [Bound for composite and nonmonic averages](../2026-12-16/binary-word-fibers-at-composite-and-nonmonic-averages-of-powers.md)

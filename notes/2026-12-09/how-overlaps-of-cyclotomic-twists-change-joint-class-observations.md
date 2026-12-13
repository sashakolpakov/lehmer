# How overlaps of cyclotomic twists change joint class observations

Fix a nontorsion algebraic unit $\alpha$ of degree $d$, with logarithmic Mahler measure $H$. From the same binary word of length $n$, observe the sums in every residue class of every stride in a finite nonempty set $\mathcal Q$ of distinct primes. These observations can be made at a finite prime $p$ and base $y$ whenever all signed returns of width $n$ at $y$ agree with those at $\alpha$. Individual class returns, with all other coefficients set to zero, are within that width. The conclusions below then hold for the actual vector of observations in $\mathbb F_p$.

Write $P_q$ for the minimal polynomial of $\alpha^q$ composed with $T^q$, and put $F=\operatorname{lcm}_{q\in\mathcal Q}P_q$, monic. Two words give the same vector exactly when their difference polynomial is divisible by $F$. Indeed splitting its coefficients by residue modulo $q$ is Fourier inversion over $\mu_q$ in characteristic zero, evaluated on $\alpha\mu_q$. Conjugation adds all the roots of $P_q$, and they are simple. Write
\[
 e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],\qquad L=\deg F/d .
\]

## A bound allowing all overlaps

Partition the conjugates of $\alpha$ by the equivalence relation that their quotient is a root of unity. Each class has the same size $t$, by Galois transitivity. For a single class $A$ let $U=\bigcup_{q\in\mathcal Q}A\mu_q$. Distinct original classes stay disjoint, and all such unions have the same size, since each $\mu_q$ is Galois invariant. All points in one union have the same modulus. Counting logarithms of moduli and counting degrees therefore gives both $|U|=tL$ and $\ln M(F)=LH$. Furthermore
\[
 L\ln(tL)\ \ge\ \sum_{q\in\mathcal Q}\frac q{e_q}\ln q.                 \tag{1}
\]
For a proof choose $X$ uniformly from $U$. Give the cosets of $\prod_q\mu_q$ meeting $U$ representatives and coordinatize $X$ by its coset and one coordinate of size $q$ for each stride. Given all its other coordinates and its coset, a $q$-coordinate is uniform on the corresponding fiber. Every fiber meeting $A\mu_q$ has all $q$ points. The set $A\mu_q$ has size $tq/e_q$, since every $q$-th power of a point of $A$ has exactly $e_q$ preimages among the conjugates. The conditional entropy of this coordinate is at least $[q/(e_qL)]\ln q$. By the chain rule and decrease under conditioning the sum of these entropies is at most $\ln(tL)$. This proves (1).

If $e_q=1$ for every selected prime, there is also the elementary bound
\[
  1+\sum_q(q-1)-(t-1)\ \le L\le\ 1+\sum_q(q-1).                      \tag{2}
\]
Within one stride all lines $a\mu_q$, $a\in A$, are disjoint. Intersections between lines of distinct strides through the same center consist only of that center. An extra intersection between lines through $a\ne b$ requires $a/b$ to have exact order $qr$: order $q$ or $r$ is excluded by individual degree preservation. The unordered pair $a,b$ thus determines the unordered pair $q,r$ and can create at most two additional incidences of intersecting lines, one for each assignment of the strides. Each meeting of $k$ different lines outside $A$ costs $k-1\le\binom{k}{2}$ in the union bound. The total loss is at most $t(t-1)$, yielding (2).

In particular every nonzero signed difference $G$ of weight $w$ which splits at every chosen stride must satisfy
\[
     LH\le \ln M(G)\le\tfrac12\ln w,\qquad dL\le\deg G .
\]
The upper measure bound follows from Parseval and Jensen. If either bound fails for every allowed width-$n$ difference, all binary words are recoverable from the combined class observations. More generally the finite peak theorem for a monic integral polynomial with unit constant coefficient gives at least $\exp(n I(LH))$ distinct vectors, where $I(h)=z\,\operatorname{arctanh}z-h$ and $z=\sqrt{1-e^{-2h}}$. This also bounds the vector collision probability above by $\exp(-n I(LH))$. No independence is needed between observations of the same word. Adding together the classes of one stride gives the ordinary scalar sum; recovering it has a separate entropy cost. [Finite peak theorem](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Exact transfer on the original word](which-prime-strides-split-an-ordinary-binary-collision-into-separate-returns.md#exact-compression-using-the-original-binary-words)

Individual degree preservation alone allows actual overlaps. For distinct odd primes $q,r$, let $\xi$ be primitive of order $qr$, set $a=2+\xi+\xi^{-1}$ and $\alpha=a\xi=(1+\xi)^2$. Here $\alpha$ is a nontorsion algebraic unit. Indeed $\Phi_{qr}(-1)=1$ by the product formula for $\Phi_{qr}$, and the embedding with $\xi=\exp(2\pi i/(qr))$ has modulus greater than one. The positive conjugate moduli of $\alpha$ are the distinct values $2+2\cos(2\pi j/(qr))$ up to $j\leftrightarrow-j$. The two conjugates of any common modulus have nonreal and conjugate phases after powering by $q$ or by $r$. Thus both powers preserve degree, while the product power identifies the two conjugates at each modulus. In each such pair their ratio has order $qr$, contributing two extra intersections, distinct because each stride has disjoint lines. Hence $t=2$ and $L=q+r-2$, attaining the lower bound in (2).

## The number of small cyclotomic exceptions after exact compression

Suppose the positive exponents occurring in the minimal polynomial of $\alpha$ have gcd one. This holds for the label of the intrinsically compressed base. Take $v$ divisible by the orders of all torsion quotients among its conjugates, with $v=1$ if there are none. Then $K_0=\mathbb Q(\alpha^v)$ has degree $d/t$. Over $B=K_0(\mu_\infty)$ the conjugates of $\alpha$ form exactly $\alpha\mu_l$ for a divisor $l$ of $v$. Indeed adjoining $\alpha$ splits $T^v-\alpha^v$ over $B$, and the Galois action embeds into $\mu_v$ through its action on $\alpha$. Every conjugate set over $\mathbb Q$ of this $B$-orbit is again a complete $\mu_l$-orbit. Thus if $l>1$ the minimal polynomial of $\alpha$ has all exponents divisible by $l$, a contradiction. Hence $\alpha\in K_0(\mu_\infty)$, and some finite cyclotomic field $A$ has $[A(\alpha):A]\le d/t$.

For a finite abelian extension $A/\mathbb Q$ and $D=[A(\alpha):A]$, the relative Dobrowolski bound of Amoroso and Zannier is
\[
  h(\alpha)\ge \frac{c}{D}
           \left(\frac{\ln\ln(5D)}{\ln(2D)}\right)^{13}
\]
with an absolute positive constant $c$. Because $H=d\,h(\alpha)$, the preceding abelian extension gives
\[
  t\ll H\left(\frac{\ln(2d)}{\ln\ln(5d)}\right)^{13}.                 \tag{3}
\]
The ratio has its displayed order uniformly on $1\le D\le d$ upon adjusting the constant, by eventual monotonicity. Independently of the exponent-gcd assumption the same upper bound holds for $b=\prod_{\zeta_q\in\mathbb Q(\alpha)}(q-1)$, with the product over primes. Apply the theorem over the compositum of these cyclotomic fields, of degree $b$, contained in $\mathbb Q(\alpha)$. In particular $H\le 1$ gives $\ln t,\ln b\ll\ln\ln(3d)$ for a compressed label. [Amoroso and Zannier, A relative Dobrowolski lower bound over abelian extensions](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)

For such a compressed label choose a band $Q\le q\le 2Q$, $Q\to\infty$. At most $O(\ln\ln(3d)/\ln Q)$ primes in it have $\zeta_q\in\mathbb Q(\alpha)$. Every remaining prime preserves degree: full relative degree $q$ would force exponent gcd divisible by $q$, while a degree strictly between one and $q$ would force $\zeta_q$ into the field by the norm and Bézout argument. Moreover **every product of distinct remaining primes preserves degree**. Induct on the number of factors. If there are at least two, every proper subproduct already generates the full original field. For any choice of last prime the index at the whole product is therefore either one or that prime, by the same norm argument at the penultimate generator. Two distinct choices force index one. In particular all inflated grids for these primes have only their original conjugates in common across distinct strides. Otherwise two distinct original conjugates would have equal powers at the product of two primes.

For every $Q\gg\ln\ln(3d)$ with a sufficiently large absolute constant, a positive fraction of the primes in the band thus has additive contributions $q-1$ to $L$. This conclusion is uniform in the choice of the band after seeing $\alpha$. In particular for any desired $T\ge1$ and $0<H\le1$, one can take
\[
  Q\asymp \ln\ln(3d)+\sqrt{(T/H)\ln(2+T/H)}
\]
with sufficiently large constants to obtain $\ln M(F)\ge T$. If $Q/\ln\ln(3d)\to\infty$, the fraction of omitted primes tends to zero. These bounds quantify the simultaneous class information in the presence of cyclotomic exceptions. Their transfer concerns measurements of the separate class sums.

# Keeping whole rows in an ordinary binary subset sum

Partition $bk$ consecutive positions into $b$ rows by their index modulo $b$. Each row contains $k$ positions. Let $x$ be a nontorsion algebraic unit, $b\ge2$, $k\ge1$, and put
```math
 S=S_k(x^b)=\left\{\sum_{i=0}^{k-1}\epsilon_i x^{bi}:\epsilon_i\in\{0,1\}\right\}.
```
Choose a maximal set $I$ of row indices containing zero on which two different elements of $S^I$ always give different weighted sums. The rows can be chosen greedily in any order after row zero. Write $m=|I|$. Then, uniformly in all the inputs,
```math
 m\gg\frac{b}{\ln(2b)\,\ln^4(2bk)},\qquad
             |S_{bk}(x)|\ge|S_k(x^b)|^m.                         \tag{1}
```
The lower bound allows collisions inside the rows. It decodes all the chosen row values simultaneously. In particular, when $k$ is at most a fixed power of $b$, every maximal selection contains $b^{1-o(1)}$ rows as $b$ grows. For a prime-field multiplier of order at least $\lceil\log_2 p\rceil$ the same conclusions hold at the original width $bk\le\lfloor\log_2\lceil\log_2p\rceil\rfloor$ for all sufficiently large primes.

Here is a finite inequality giving more information than (1). For $m<b$ take
```math
 t=1+\left\lfloor\frac{\ln b}{\ln(b/m)}\right\rfloor .
```
Writing $d=[\mathbb Q(x):\mathbb Q]$ and $H=\ln M(x)$, we have
```math
            d\le2kmt,\qquad bH\le mt\ln(mt k^2).                 \tag{2}
```
In particular, observing maximality with just $m$ rows imposes an explicit cutoff in the degree as well as a bound on the measure. A second proof with a quadratic polynomial system gives $d\le3k m(m+1)/2$ independent of $b$, which can be preferable at smaller $m$. [Quadratic-system bound](how-many-rows-of-binary-powers-add-injectively.md)

## Expressing all residue powers with signed short polynomials

Put $\beta=x^b$ and index a vector of length $m$ by the selected rows. Make a $b$ by $m$ matrix $A(Y)$ over $K=\mathbb Q(Y)$. At a selected index use its coordinate row. At every other index $i$, maximality gives two different inputs in $S^I\times S$ with the same image after the new row is included. Their last coordinates differ, since the selected rows add injectively. Taking signed differences of representative words gives
```math
       x^i=\sum_{r\in I}\frac{P_{ir}(\beta)}{Q_i(\beta)}x^r,\qquad
             Q_i(\beta)\ne0 .
```
Each $P_{ir},Q_i$ is ternary of degree less than $k$. Use $P_{ir}/Q_i$ as the entries of row $i$, including $Q_i=1$ at each coordinate row. All entries specialize at $\beta$, and the matrix has column rank $m$ both before and after specialization. Write $U$ for its column space over $K$.

Define the operator $C$ on $K^b$ by
```math
            C(w_0,\ldots,w_{b-1})=(w_1,\ldots,w_{b-1},Yw_0).
```
The field $K[T]/(T^b-Y)$ acts on $K^b$ with $T$ acting as $C$. Indeed $C^b=Y$, the polynomial is irreducible by Eisenstein at $Y$, and both vector spaces have dimension $b$. Identify this representation with $\mathbb Q(T)$, where $Y=T^b$. Normalize the order of vanishing at $T=0$ by $v(T)=1$. On $K^\times$ the values of $v$ belong to $b\mathbb Z$.

The nonzero elements of $U$ have at most $m$ distinct valuation residues modulo $b$. In fact elements of distinct residues are independent over $K$, since a nontrivial linear combination has a unique summand of least valuation. Let $D\subset\mathbb Z/b\mathbb Z$ be this set of residues. Translation of $D$ by $r$ gives the residues for $C^r U$.

## A full-rank matrix from translates with empty intersection

Take $r_1=0$ and choose $r_2,\ldots,r_t$ independently and uniformly modulo $b$. The expected size of the intersection of the $D+r_j$ is $|D|^t/b^{t-1}\le b(m/b)^t<1$. Fix a choice with empty intersection, using representatives in $[0,b)$. It follows that the corresponding translates of $U$ have zero common intersection.

Set up the homogeneous linear equations in $mt$ variables, with each $v_j$ now denoting an $m$-vector of unknowns,
```math
                 A v_1-C^{r_j} A v_j=0\qquad (2\le j\le t).
```
The equations have zero kernel over $K$: the common vector lies in all the selected translates of $U$, and each of their defining matrices is injective. In each scalar equation the only two denominators are $Q_i$ and $Q_{(i+r_j)\bmod b}$. Clear both. Entries of the resulting integral matrix have degree at most $2k$ and coefficient one-norm at most $k^2$. Indeed a shifted row introduces at most one extra factor $Y$, and otherwise each entry is a product of two ternary polynomials. The terms belong to different column blocks.

There is a nonzero minor $L(Y)$ of size $mt$. Its degree is at most $2kmt$, and the determinant expansion gives $`\ln M(L)\le\ln\|L\|_1\le mt\ln(mt k^2)`$. The multiplicity of the factor at $\beta$ is important. Write $e=[\mathbb Q(x):\mathbb Q(\beta)]$. For every conjugate $\xi$ of $x$ over $\mathbb Q(\beta)$ put $z_\xi=(\xi^r)_{r\in I}$. Then
```math
         A(\beta) z_\xi=(\xi^i)_{0\le i\lt b},\qquad
          C(\beta)(\xi^i)_i=\xi(\xi^i)_i.
```
The $e$ vectors on the right are independent by Vandermonde, since $e\le b$. Thus the $z_\xi$ are independent. For each $\xi$, a kernel vector for the specialized system has first block $z_\xi$ and subsequent blocks $\xi^{-r_j}z_\xi$. They remain independent on the square minor, which retains every column. Its corank at $\beta$ is at least $e$. Constant row operations over $\overline{\mathbb Q}$ therefore give at least $e$ rows divisible by $Y-\beta$. By conjugation the minimal polynomial of $\beta$ to the power $e$ divides $L(Y)$.

Finally $d=e\deg\beta$ and $e\ln M(\beta)=bH$. Comparing degrees and measures proves (2). If $m\le b/2$ then $t\le1+\log_2 b$, and $2kmt\ll kb\ln(2b)$. Voutier's bound gives $H\gg1/\ln^3(2d)$ uniformly over nontorsion units. Substitution in (2) gives (1). If $m>b/2$ the conclusion already holds. [Voutier's explicit degree bound](https://arxiv.org/abs/1211.3110)

For fixed row width $k$ and fixed maximal size $m$, (2) gives a **finite catalogue over every stride at which a row was omitted**. If $b>m^2$ then $t=2$. Thus $d\le4km$ and $b\le2m\ln(2mk^2)/v(4km)$, where $v$ is the explicit lower bound for the logarithmic measure in degrees at most its argument. If $m<b\le m^2$, there are already finitely many strides and the first collision gives $d<bk$. For every retained stride enumerate the nonzero signed words of degree below $bk$, factor them and check the row choices by exact reduction modulo each noncyclotomic factor. This computes the complete finite catalogue without a source coefficient bound. The condition $m<b$ is necessary because every row may be readable at arbitrarily large degree. [Explicit formula for the lower bound](four-exceptional-offsets-for-two-rows-of-binary-powers.md#an-integer-sumset-from-every-mixed-collision)

## An exact minor with relative degree two

Take $x$ to be the positive root of $T^4-T^2-1$, $b=6$ and $k=1$. The first four powers are independent over the rationals. The remaining two rows satisfy $x^4=1+x^2$ and $x^5=x+x^3$, so $`I=\{0,1,2,3\}`$ is maximal. Here $x^2$ is the golden ratio, $\beta=x^6$ has minimal polynomial $Y^2-4Y-1$, and $e=2$.

For the three translates $0,2,4$ the system is already square. Its determinant is exactly $Y^2(Y^2-4Y-1)^2$. The repeated factor accounts for the two conjugates above each value of $\beta$. The following PARI/GP calculation uses the same row order and shift convention as the proof.

```gp
{
A=matconcat([matid(4);[1,0,1,0;0,1,0,1]]);
C=matrix(6,6,i,j,if(j==i+1,1,if(i==6 && j==1,y,0)));
Z=matrix(6,4);
G=matconcat([A,-C^2*A,Z; A,Z,-C^4*A]);
if(!polisirreducible(x^4-x^2-1),error("degree"));
if(matdet(G)!=y^2*(y^2-4*y-1)^2,error("multiplicity"));
}
```

## Finite fields and the remaining loss

The same proof can be used through a single characteristic-zero lift. For explicit sufficient hypotheses let $p$ be prime, $x\in\mathbb F_p^\times$,
```math
     \mathop{\mathrm{ord}}_p(x)>2(bk)^2,\qquad \ln p>2bk\ln(2bk).
```
If all binary words on the $bk$ sites have different values, all rows may be selected. Otherwise trim a nonzero signed collision word to a monic polynomial of degree less than $bk$ with constant term $\pm1$. An irreducible factor with a root at $x$ modulo $p$ gives a unit $\alpha$ of degree below $bk$ and $M(\alpha)\le\sqrt{bk}$ by Jensen and Parseval. A cyclotomic factor of index $q$ would have $`\mathop{\mathrm{ord}}_p(x)\mid q`$ and $q\le2\varphi(q)^2\le2(bk)^2$. Every signed difference at any subset of these sites has norm at $\alpha$ of absolute value at most $(bk)^{bk}M(\alpha)^{bk}<p$. A difference vanishes at $x$ precisely when it vanishes at $\alpha$, so the whole equality partition and maximality transfer. The displayed hypotheses hold eventually at the original width. [Related lift with a sharper order condition for two rows](lifting-two-row-sums-and-attaining-four-exceptional-offsets.md)

There is also a conclusion about the binary digits themselves at the original mark. For example, at all but $a^{o(1)}$ of the prime strides $\sqrt a\le b\le2\sqrt a$, a single row of length $k=\lfloor a/b\rfloor$ has every one of its $2^k$ words distinct. This follows from the stride theorem for length $a$ by restriction to its first $k$ entries. For **each** such stride, (1) retains at least $c a/\ln^5(2a)$ original positions on which every binary word has a different sum. The retained positions consist of whole residue classes inside the first $bk$ sites. Indeed $bk>a-b$, and every selected assignment of bits labels distinct row values. The prime number theorem gives many more than $a^{o(1)}$ primes in the indicated interval. The same argument applies to integer strides there. [Uniform count of strides with an internal binary collision](how-many-power-strides-can-have-small-calibrated-subset-sums.md)

A full row contributes $k\ln 2$ to the logarithm of the image whenever all its $2^k$ binary words are distinct. Even in that favorable case (1) allows the retained fraction $m/b$ to tend to zero. For two prescribed rows a separate argument excludes all but four offsets when the prime stride is sufficiently large relative to $k$. The uniform exponential bound on all ordinary positions remains open. [Sharp two-row bound and fixed-stride test](four-exceptional-offsets-for-two-rows-of-binary-powers.md)

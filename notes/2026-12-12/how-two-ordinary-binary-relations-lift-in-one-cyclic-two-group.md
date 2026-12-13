# How two ordinary binary relations lift in one cyclic two-group

Let $U_0,U_1,U_2$ be independent uniform binary polynomials of width $m$ and $D_i=U_i-U_0$. Two different divisibility tests on these same three words give an exact finite counting criterion and a quantitative law for common lifts through a growing number of dyadic precisions.

## One finite kernel detects the degree of a common factor

On $D_1D_2\ne0$ strip the initial powers of $T$ and normalize signs to obtain monic polynomials $A,B$ of degrees $a,b$. Define the square integer matrix $S$ for the map $(u,v)\mapsto Au+Bv$ with $\deg u<b$, $\deg v<a$, and output degree below $a+b$. Allow an empty matrix. Put $g=\deg\gcd(A,B)$ and let $C$ be the total degree, with multiplicities, of the common cyclotomic factors. The number $C$ can be read using only the fixed list $\Phi_h$ with $\varphi(h)<m$, by repeated monic divisions of $A,B$. The elementary bound $\varphi(h)\ge\sqrt{h/2}$ makes $h\le2m^2$ sufficient.

Over the cyclic additive group $\mathbb Z/2^k$, let $K_k=\ker S$. Write $e_k$ for the binary dimension of its image under coordinatewise reduction modulo two. Then, with $K_0$ the trivial group,

```math
 e_k=\log_2(|K_k|/|K_{k-1}|),\qquad
 g\le e_k\le g+\frac{m\log_2 m}{k}.
```

Indeed the rational kernel dimension is $g$, by dividing through the monic gcd and using coprimality of the resulting two factors. In integer Smith form the nonzero entries $s_i$ contribute one each to $e_k$ exactly when $2^k\mid s_i$, and each of the $g$ zero entries contributes one. This also proves the formula for the ratio. The product of the nonzero Smith entries in absolute value divides any nonzero maximal-rank minor. Every column of $S$ has Euclidean norm at most $\sqrt m$. Hadamard's inequality at rank $a+b-g$ bounds that product by $m^{(a+b-g)/2}\le m^m$. The empty product is one.

At $m=m(d)=\lceil d(\log(2d))^4\rceil$, set $k=\lceil3m\log_2(m)/d\rceil$ and count the event $D_1D_2\ne0$ and $e_k-C\ge d$. A common noncyclotomic irreducible factor of degree $d$ implies this event. Conversely the event implies $g-C\ge2d/3$. Thus the event's probability is at most $\exp(-cm)$ for some $c>0$ and all sufficiently large $d$ if and only if Lehmer's conjecture holds. The implication from a gap uses the bound for *any* common noncyclotomic irreducible divisor. Failure of Lehmer gives a subsequence of degree records on which a single common simple factor of the prescribed degree occurs with probability $\exp(-o(m))$. Both implications use the preceding three-word theorem. The kernel test uses modulus of bit length $O((\log d)^5)$, in addition to the fixed cyclotomic divisions. [Degree-record criterion for three ordinary words](which-factor-two-ordinary-binary-collisions-recover.md#three-ordinary-words-sharing-a-single-endpoint)

## The conditional law of common lifts modulo four

Fix a monic binary polynomial $F$ of degree $d$ with $F(0)=1$. Write $R=\mathbb F_2[T]/F$ and let $F_0$ denote its monic zero-one integral lift. Let $X,Y$ be the zero-one masks recording $D_1,D_2$ modulo two. They are independent uniform masks, also independent of $U_0$. Given $A,B\in R$, represented in degrees below $d$, condition on

```math
 X\equiv FA,\quad Y\equiv FB \pmod {F^2}
```

in characteristic two. For $m\ge3d$ let $J=\lfloor(m-2d)/d\rfloor$ and $\delta=(1+3\cdot2^{-J})^d-1$. Given any nonempty family $\mathcal G\subseteq R$, set $`N=|\{(Ag,Bg):g\in\mathcal G\}|`$. For triples drawn with the stated conditioning, the probability that some $F_0+2g$, $g\in\mathcal G$, divides both true differences modulo four is

```math
 \frac{N}{4^d}(1+\theta),\qquad |\theta|\le\delta .
```

Here $g$ in the proposed factor is represented by its zero-one polynomial. This includes reducible and repeated $F$ and does not require $A$ or $B$ to be a unit.

To verify the lifting condition, write $Q_X$ for the zero-one lift of the characteristic-two quotient $X/F$ and $E_X=(X-F_0Q_X)/2\pmod{(2,F)}$. At the coefficient level $D_1=X-2(U_0\odot X)$, with $\odot$ denoting coefficientwise multiplication. The quotient of $D_1$ by the proposed lift, if it exists modulo four, must have the form $Q_X+2H$. Equating the terms after division by two gives precisely $E_X+(U_0\odot X)=Ag$ in $R$ as the condition for a suitable $H$ to exist. The analogous condition holds for $Y$. Hence the two conditions ask whether a translate of the random vector

```math
 V=\sum_{j=0}^{m-1}(U_0)_j\,(X_jT^j,Y_jT^j)\quad\text{in }R^2
```

belongs to the $N$-point target set.

Conditional on the complete masks $X,Y$, the vector $V$ is exactly uniform on the binary span of the displayed columns. For any target, including one translated by the mask-dependent $(E_X,E_Y)$, the pointwise error relative to $4^{-d}$ is at most the number of nonzero linear functionals killing all columns. It suffices to bound its expectation. Conditioning on the two residues modulo $F^2$ leaves all bits at indices $j\ge2d$ jointly independent fair, since the first $2d$ bits of each mask have a unique assignment giving any required residue.

For a pair of functionals $(\lambda,\mu)$ and a suffix index $j$, the probability the column is killed equals $1/2$ when $(\lambda(T^j),\mu(T^j))\ne(0,0)$ and one otherwise. Multiply over the suffix, keeping $J$ blocks of $d$ consecutive indices. On each block the pair of functionals maps bijectively onto all $d$ pairs of bits by evaluation on these powers, since $T$ is a unit and $1,T,\ldots,T^{d-1}$ are a basis. If $w_i$ counts the nonzero pairs in block $i$, Hölder on the nonzero pairs of functionals gives

```math
 \sum_{(\lambda,\mu)\ne0}\prod_{i=1}^J2^{-w_i}
 \le \prod_{i=1}^J
 \left(\sum_{(\lambda,\mu)\ne0}2^{-Jw_i}\right)^{1/J}
 =(1+3\cdot2^{-J})^d-1 .
```

This proves the pointwise estimate and, by summing it, the family formula. It also shows that with conditional probability at least $1-\delta$ over the two masks their columns span all of $R^2$. In that case the conditional law upon exposing the remaining common base word is exactly uniform.

For all lifts take $\mathcal G=R$. Then $N=2^{d-s}$, where $s=\deg\gcd(A,B,F)$, because the kernel of $g\mapsto(Ag,Bg)$ consists precisely of the multiples of $F/\gcd(A,B,F)$ in $R$. For $s=0$ there is at most one common lift and its existence probability is $2^{-d}(1+\theta)$. If additionally $F$ is reciprocal of even degree and the lift must be reciprocal with constant one, the $d/2$ freely chosen interior coefficients give $N=2^{d/2}$. The probability becomes $2^{-3d/2}(1+\theta)$. The uniform error tends to zero once $J-\log_2 d$ tends to infinity.

For an exact example take $m=20$, $F=T^2+T+1$, $A=1$, and $B=T$. Each of the two reciprocal lifts $T^2+T+1$ and $T^2+3T+1$ divides both differences with conditional probability $65617/1048576$. Their events are disjoint. For the computation start with the four zero remainders for $X,Y$ modulo $F^2$ and $D_1,D_2$ modulo the proposed lift over $\mathbb Z/4$. At index $j$, for each of the eight assignments $(x,y,u)$ add its count to the state translated by $(xT^j,yT^j,(1-2u)xT^j,(1-2u)yT^j)$. There are $4503599627370496$ triples with the prescribed two binary remainders, of which $281822869061632$ have both remaining remainders zero for each lift. The estimate predicts $1/16$ for each lift with relative error at most $(1+3/256)^2-1$.

## Counting a family of higher lifts together

Continue with the same conditioning and suppose $\gcd(A,B,F)=1$. Take $q$ to be a power of two, $q\ge2$. Choose $L$ distinct monic degree-$`d`$ polynomials modulo $2q$ all reducing to $F$. Given the prescribed binary residues, the probability some member divides both differences is

```math
 Lq^{-2d}(1+\theta_q),\qquad
 |\theta_q|\le
 \left(\sum_{a,b\bmod q}
 \left[\frac{1+|\cos(\pi a/q)|+|\cos(\pi b/q)|
                         +|\cos(\pi(a+b)/q)|}{4}\right]^J\right)^d-1.
```

For a fixed member $P$, use the power basis of $R_q=(\mathbb Z/q)[T]/P$. In the power basis modulo $2q,P$ the remainder of $X$ has even coordinates since $F\mid X$. Their halves determine a target in $R_q$; the same applies to $Y$. Conditional on the complete masks, divisibility of both differences asks that the independent fair sign bits $(U_0)_j$ give exactly this target when they select a subset of the columns $(X_jT^j,Y_jT^j)$. For a pair of additive characters let $a_j,b_j\bmod q$ give their individual phases on $T^j$. The modulus of the conditional Fourier factor of one fair bit is $|\cos(\pi(a_jX_j+b_jY_j)/q)|$. Drop the prefix using the bound by one. Averaging over the two independent suffix bits gives the bracket in the displayed estimate at $a_j,b_j$. The suffix pairs are independent after the binary conditioning. For each block of $d$ sites the pair of characters maps bijectively to the entire list of its $d$ phase pairs, because $P$ is monic with odd constant coefficient. Hölder over the $J$ blocks and Fourier inversion give the displayed relative error for $L=1$. Taking absolute values before averaging allows the two targets to depend arbitrarily on the masks.

Distinct family members give disjoint divisibility events. If two common monic lifts first differ in digit $2^t$, their difference modulo $2^{t+1}$ is $2^t h$ for a nonzero polynomial of degree below $d$ modulo two. Subtract the two factorizations of each difference. Monic division modulo $2^t$ makes their cofactors equal there. Dividing by $2^t$ and reducing modulo $(2,F)$ then gives $hA=hB=0$. The unit-ideal hypothesis forces $h=0$. Summing the one-member estimate proves the formula.

For reciprocal $F$ of even degree, the family of all reciprocal monic lifts with constant one has $L=q^{d/2}$. Its conditional survival probability is $q^{-3d/2}(1+\theta_q)$. To bound the error, the displayed bracket is at most $`\exp[-(\|a/q\|^2+\|b/q\|^2)/2]`$, where $`\|\cdot\|`$ is distance to the nearest integer. This follows from $`1-|\cos(\pi x)|\ge2\|x\|^2`$. With $u=J/(2q^2)$, the error bound is at most

```math
 \left(1+\frac{2e^{-u}}{1-e^{-u}}\right)^{2d}-1 .
```

Indeed each positive absolute integer residue $j$ has at most two representatives and $j^2\ge j$. At the specified $m(d)$, the relative error is $o(1)$ uniformly for dyadic $q\le(\log d)^{3/2}/2$. Taking the largest dyadic $q\le\sqrt J$ instead bounds the relative factor $1+|\theta_q|$ by $C^d$ for an absolute $C$. Thus every prescribed binary quotient pair has conditional probability at most $(C_1 J^{-3/4})^d$ of a common reciprocal lift at this precision. For this upper bound one may even drop $\gcd(A,B,F)=1$, by a union bound over the individual candidates. The result counts simultaneous divisibility through all these digits on the same three words. In particular the loss from requiring reciprocity can be measured after exposing two binary quotient residues.

For a check at modulus eight take $m=40$, $F=T+1$, $A=1$ and $B=0$. The same recurrence, now reducing the last two coordinates modulo each of the four monic linear lifts over $\mathbb Z/8$, gives conditional probability $592391503947430736625/2361183241434822606848$ that one divides both differences. Its relative deviation from $1/4$ is below $0.00356$, while the displayed Fourier sum is below $0.01463$.

The kernel criterion needs control at bit depth $O((\log d)^5)$, whereas the counting estimate just proved controls bit depth of order $\log\log d$ uniformly. The degree criterion also subtracts cyclotomic factors. An exponential bound in the full word length for the remaining noncyclotomic probability is open.

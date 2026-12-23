# Finite width moments and the ranked representation count

Previously we took the width limit for one fixed algebraic unit before passing to a sequence of increasing degrees. Here the degree can grow almost as fast as the width. This permits comparing the [finite rank test at different indices](one-prescribed-width-for-the-tauberian-rank-test.md) with just one width at each index.

## The simultaneous limit

Let $\theta$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Work under the following assumptions and set

~~~math
   d\to\infty,\qquad H\ln d\to0,\qquad
   d(\ln d)^6\le n\le d(\ln d)^{15},\qquad
               A=\sum_{i=0}^{n-1}\{0,\theta^i\}.                     \tag{1}
~~~

All conclusions also hold with $\theta$ replaced in the sum by **any** reduction of $\theta$ to an $n$-bit prime. We impose no condition on the number of conjugates on the unit circle or on degree drops under powers.

Let $m(A)$ be the number of ordered representations as $a+b$ with $a,b\in A$ at rank $`|A|`$, largest count first. We count ordered pairs of elements of the support, allowing $a=b$. Then

~~~math
 \boxed{\begin{aligned}
        \ln\frac{|A|}{m(A)}
              &=\left(\tfrac12\ln(4/3)+o(1)\right)d,
       \\ -\ln\Pr(a+b-c\in A)
              &=\left(\ln(3\sqrt3/4)+o(1)\right)d,
       \\ \ln\frac{|jA|}{|A|}
              &=d\ln j+o(d)\qquad(j\ge1\text{ fixed}).
 \end{aligned}}                                                       \tag{2}
~~~

Here $a,b,c$ are independent uniform samples from $A$, and $jA$ denotes a sum of $j$ copies.

More generally fix an integer matrix $M$ mapping $\mathbb Z^r$ onto $\mathbb Z^k$, where $1\le k\le r$. Write $p(y)$ for the output probabilities of $M$ on $r$ independent uniform inputs from $A$. For every fixed $t>0$,

~~~math
   \boxed{\displaystyle
      \frac1d\ln\left(|A|^{k(t-1)}\sum_y p(y)^t\right)
               =\Phi_M(t)+o(1),}                                     \tag{3}
~~~

where

~~~math
        \Phi_M(t)=\tfrac12\max_{\Gamma\succ0,\,\Gamma_{ii}=1}
           \big(t\ln\det\Gamma+(1-t)\ln\det(M\Gamma M^{\mathsf T})\big).
~~~

This is the same function as in the [iterated limit](moments-of-fixed-linear-images-of-distinct-binary-sums.md#the-formula).

## Adding the missing coordinates

Let $P$ be the minimal polynomial of $\theta$. Use the [stable recurrence lemma (1)–(3)](a-stable-recurrence-with-few-extra-roots.md#a-single-width-for-all-the-later-projections) with $L=\ln d$, $\ell=\ln L$. It gives a multiple $Q=P U$ with $U$ cyclotomic or a product of cyclotomic factors, possibly empty. Write $D=d+a$ for its degree. We have $a=o(d)$, stability at a width between $dL^5$ and $2\lceil dL^5\rceil$ and parameter $\ell^{-10}$. This supplies the hypotheses of the [binary volume theorem](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#hypotheses-and-statement), since $n/m\ge L/3$ for the stability width $m$.

In the power basis modulo $Q$ write $`v_i`$ for the first $n$ power columns, $\Lambda=\mathbb Z^D$ for the lattice and put

~~~math
      B=\sum_{i\lt n}\{0,v_i\},\qquad Z=\sum_{i\lt n}[-v_i/2,v_i/2].
~~~

Thus $B$ is contained in a translate of $Z$. In these coordinates or after a common linear change, writing $v$ for the covolume, we have

~~~math
 \ln |jB|=\ln(|Z|/v)+D\ln j+O(d/\ell),\qquad
                   |Z+F|\le |Z|e^{o(d)}                              \tag{4}
~~~

for a centered fundamental cell $F$, by (1) and (5) at the same link. Reduction of remainders modulo $P$ is a linear map $\pi$ with kernel of dimension $a$ and $\pi B=A$ in power coordinates.

We need to keep the geometry of the powers after adding the extra coordinates. The following observation does this for any spanning list. In Lewis coordinates for the two lists write the full and projected columns as $`c_i u_i,b_i w_i`$, respectively, where all directions are unit vectors. Thus

~~~math
       \sum c_i u_i u_i^{\mathsf T}=I_D,\qquad
                  \sum b_i w_i w_i^{\mathsf T}=I_d .
~~~

The transformed projection $C$ satisfies $`Cu_i=(b_i/c_i)w_i`$. Neither list has a zero column. Consequently

~~~math
      CC^{\mathsf T}=\sum (b_i/c_i)b_i w_iw_i^{\mathsf T}
                       \preceq\|C\| I_d.
~~~

Taking norms proves $`\|C\|\le1`$, so $`b_i\le c_i`$. Put $`R=I_D-C^{\mathsf T}C`$. Then $`0\preceq R\preceq I_D`$ and

~~~math
   \mathop{\mathrm{tr}}R=\sum (c_i-b_i^2/c_i)\le 2\sum(c_i-b_i)=2a.
~~~

Split the inner products of $`u_i,u_j`$ using $R$ and $C^{\mathsf T}C$. The fourth power of each sum is bounded by eight times the sum of the fourth powers. For the $R$ part we can replace fourth powers by squares and sum to obtain $`\mathop{\mathrm{tr}}(R^2)\le2a`$. For the other part use $`c_i(b_i/c_i)^4\le b_i`$. Hence

~~~math
   \sum_{i,j} c_i c_j \langle u_i,u_j\rangle^4
       \le 16a+8\sum_{i,j}b_i b_j\langle w_i,w_j\rangle^4=o(d).        \tag{5}
~~~

The last equality uses the [finite window fourth moment](fourth-moments-in-finite-windows-of-powers.md) for the original polynomial $P$ only. This avoids any simplicity assumption on $Q$.

## From columns to representation counts

In the full Lewis coordinates, $2Z$ has support function $`\sum_i c_i|\langle x,u_i\rangle|`$. With probabilities $`c_i/D`$, (5) gives the small fourth moment in the [zonoid volume theorem](the-energy-of-a-zonoid-with-small-fourth-moment.md#the-statement). Thus the volume radius and the mean support of $2Z$ are both $(1+o(1))\sqrt{2D/\pi}$. Together with (4) this proves the assumptions of the [lattice transfer theorem (3)](transferring-moments-from-a-zonotope-to-lattice-subsets.md#the-transfer-theorem) after rescaling. Apply that theorem to $B$ and $\pi$. It gives (3) since $D/d\to1$.

For $M=(1,-1)$ the exponent is

~~~math
        \psi(t)=\ln2+\tfrac t2\ln t-\tfrac{t+1}2\ln(t+1).
~~~

Taking $t=2$ gives the energy in (2). For every fixed $u>0$ we also get

~~~math
  \frac1d\ln\frac{\#\{z:|A\cap(A+z)|\ge |A| e^{-ud}\}}{|A|}
                       =\ln 2+\tfrac12\ln(1-e^{-2u})+o(1).          \tag{6}
~~~

Indeed the [exponential tilt](the-number-of-popular-translates-of-distinct-binary-sums.md#from-moments-to-counts) only uses convergence of the log moments at fixed positive arguments. For the upper bound use $t$ with $-\psi'(t)=u$. For the lower bound take a slightly smaller $u'$ and its corresponding $t'$. The weights proportional to the $t'$ powers of the intersection fractions concentrate at log loss $u'd+o(d)$ by comparing the moments at $t'\pm s$ for small fixed $s$. Let $u'$ increase to $u$. This gives $\psi(t)+tu$ as claimed. The unique zero of the right side is $\tfrac12\ln(4/3)$. Subtracting one input from the sum of all powers permutes $A$, so the ordered sum and difference lists agree up to translation. This proves the first line of (2). The same tilt gives the [profile for any fixed number of shifts](the-number-of-popular-translates-of-distinct-binary-sums.md#the-profile).

For the cardinalities, use the integer lattice before projection. Write $`C_0=2Z\cap\ker\pi`$ and $`R_j=|jC_0\cap\Lambda|`$. Then $`R_1\le R_j\le(1+4j)^a R_1`$ by covering $`jC_0`$ by translates of $`C_0/2`$ in the kernel and subtracting one point per translate. Every projection fiber in $jB$ contains at most $`R_j`$ points. Conversely lift each point of $jA$ once into $jB$ and add all $`R_1`$ lattice points in $`C_0`$. This gives $`R_1|jA|`$ distinct lattice points in a translate of $`jZ+C_0`$. As in the [kernel covering argument](transferring-moments-from-a-zonotope-to-lattice-subsets.md#removing-a-kernel-of-small-dimension), $`C_0`$ is covered by $e^{o(d)}$ translates of $\epsilon Z$ with $\epsilon\to0$. Attaching the cell $F$ and using (4) gives, for fixed $j$,

~~~math
      |jB|/R_j\le |jA|\le j^D|Z|\,e^{o(d)}/(vR_1).
~~~

Applying (4) to the first term and taking the ratio with $j=1$ proves the last line of (2).

Finally the log absolute norm of a nonzero difference of two readings, or of any one row of two output tuples, is at most $nH+d\ln(Cn)$ for a fixed constant $C$ depending on the matrix or digit size. Under (1) this is $o(n)$, below the log of any $n$-bit prime. Thus all equality partitions used here survive reduction, including those of the shifts with positive counts.

## A lower bound in prime cycles from the doubling alone

Here is a consequence of (2) whose hypotheses use no lift, rank or moment. At any $n$-bit prime take $x$ of order at least $n$ and let $A$ be the support of its first $n$ binary powers. Put $`S=\ln|A|`$ and $`K=|A+A|/|A|`$. If

~~~math
    \frac{S\ln n}{n}\to0,\qquad
    \frac{n}{(\ln n)^{13}}\le\ln K\le\frac{n}{(\ln n)^7},
~~~

then

~~~math
    \boxed{\displaystyle
        \frac{m(A)}{|A|}
                 =K^{-\ln(4/3)/(2\ln2)+o(1)} .}                     \tag{7}
~~~

In particular at least $`|A|`$ residues each have at least $`|A|K^{-0.208}`$ ordered representations for all sufficiently large inputs along such a sequence.

Indeed apply the [degree bound (3)](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row) to the entire support. It gives a lift with $d=O(\ln K)$ and $nH\le S$, whose binary partition agrees with the given one. The double sums lift too since $`nH+d\ln(2n)<\ln p`$. In embedding coordinates the absolute values of these double sums are bounded by $`2n\max(1,|\sigma\theta|)^n`$ at each embedding $\sigma$. Shrinking every radius by the same factor so that the product over the $d$ embeddings is $4^{-d}$ gives boxes containing at most one point each, by the integral norm of a nonzero difference. Covering by translates costs at most $e^{nH+O(d\ln n)}$ boxes, counting complex places twice in the product. Thus $\ln K\ll d\ln n$ as $S\ge nH$.

We obtain $n/(\ln n)^{14}\ll d\ll n/(\ln n)^7$, so (1) holds. The first and third estimates in (2) give (7). By the same proof the second gives $\Pr(a+b-c\in A)=K^{-\ln(3\sqrt3/4)/\ln2+o(1)}$. The estimate (7) improves the elementary lower bound on the ranked count in this range. To apply it to uniform growth still requires control of the size of $K$ at the selected inputs.

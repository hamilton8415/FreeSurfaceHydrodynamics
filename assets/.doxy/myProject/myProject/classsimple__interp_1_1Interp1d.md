

# Class simple\_interp::Interp1d



[**ClassList**](annotated.md) **>** [**simple\_interp**](namespacesimple__interp.md) **>** [**Interp1d**](classsimple__interp_1_1Interp1d.md)






















## Public Types

| Type | Name |
| ---: | :--- |
| typedef std::pair&lt; double, double &gt; | [**point\_t**](#typedef-point_t)  <br> |
| typedef std::vector&lt; point\_t &gt; | [**table\_t**](#typedef-table_t)  <br> |




















## Public Functions

| Type | Name |
| ---: | :--- |
|   | [**Interp1d**](#function-interp1d-12) (const std::vector&lt; double &gt; & x, const std::vector&lt; double &gt; & y) <br> |
|   | [**Interp1d**](#function-interp1d-22) (const table\_t & table) <br> |
|  double | [**eval**](#function-eval-13) (const double & x) const<br> |
|  double | [**operator()**](#function-operator) (const double & x) const<br> |
|  void | [**update**](#function-update) (const std::vector&lt; double &gt; & x, const std::vector&lt; double &gt; & y) <br> |


## Public Static Functions

| Type | Name |
| ---: | :--- |
|  double | [**eval**](#function-eval-23) (const std::vector&lt; double &gt; & x\_table, const std::vector&lt; double &gt; & y\_table, const double & x\_eval) <br> |
|  double | [**eval**](#function-eval-33) (const table\_t & table, const double & x) <br> |
|  table\_t | [**make\_table**](#function-make_table) (const std::vector&lt; double &gt; & x, const std::vector&lt; double &gt; & y) <br> |


























## Public Types Documentation




### typedef point\_t 

```C++
typedef std::pair<double, double> simple_interp::Interp1d::point_t;
```




<hr>



### typedef table\_t 

```C++
typedef std::vector<point_t> simple_interp::Interp1d::table_t;
```




<hr>
## Public Functions Documentation




### function Interp1d [1/2]

```C++
simple_interp::Interp1d::Interp1d (
    const std::vector< double > & x,
    const std::vector< double > & y
) 
```




<hr>



### function Interp1d [2/2]

```C++
explicit simple_interp::Interp1d::Interp1d (
    const table_t & table
) 
```




<hr>



### function eval [1/3]

```C++
double simple_interp::Interp1d::eval (
    const double & x
) const
```




<hr>



### function operator() 

```C++
double simple_interp::Interp1d::operator() (
    const double & x
) const
```




<hr>



### function update 

```C++
void simple_interp::Interp1d::update (
    const std::vector< double > & x,
    const std::vector< double > & y
) 
```




<hr>
## Public Static Functions Documentation




### function eval [2/3]

```C++
static double simple_interp::Interp1d::eval (
    const std::vector< double > & x_table,
    const std::vector< double > & y_table,
    const double & x_eval
) 
```




<hr>



### function eval [3/3]

```C++
static double simple_interp::Interp1d::eval (
    const table_t & table,
    const double & x
) 
```




<hr>



### function make\_table 

```C++
static table_t simple_interp::Interp1d::make_table (
    const std::vector< double > & x,
    const std::vector< double > & y
) 
```




<hr>

------------------------------
The documentation for this class was generated from the following file `include/FreeSurfaceHydrodynamics/interp1d.hpp`


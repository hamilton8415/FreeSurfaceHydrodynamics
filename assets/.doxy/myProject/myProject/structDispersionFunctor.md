

# Struct DispersionFunctor



[**ClassList**](annotated.md) **>** [**DispersionFunctor**](structDispersionFunctor.md)










































## Public Functions

| Type | Name |
| ---: | :--- |
|   | [**DispersionFunctor**](#function-dispersionfunctor) (double omega, double depth, double grav) <br> |
|  int | [**inputs**](#function-inputs) () const<br> |
|  int | [**operator()**](#function-operator) (const Eigen::VectorXd & x, Eigen::VectorXd & fvec) const<br> |
|  int | [**values**](#function-values) () const<br> |




























## Public Functions Documentation




### function DispersionFunctor 

```C++
inline DispersionFunctor::DispersionFunctor (
    double omega,
    double depth,
    double grav
) 
```




<hr>



### function inputs 

```C++
inline int DispersionFunctor::inputs () const
```




<hr>



### function operator() 

```C++
inline int DispersionFunctor::operator() (
    const Eigen::VectorXd & x,
    Eigen::VectorXd & fvec
) const
```




<hr>



### function values 

```C++
inline int DispersionFunctor::values () const
```




<hr>

------------------------------
The documentation for this class was generated from the following file `src/LinearIncidentWave.cpp`


// Quarter of an annulus. One axial layer in plane strain.
// n radial subdivisions, nt circumferential subdivisions.
DefineConstant[ a = 2, b = 4, n = 4, nt = 10 ];
h = (b-a)/n;
Point(1) = {0,0,0};
Point(2) = {a,0,0};
Point(3) = {b,0,0};
Point(4) = {0,b,0};
Point(5) = {0,a,0};
Line(1) = {2,3};
Circle(2) = {3,1,4};
Line(3) = {4,5};
Circle(4) = {5,1,2};
Curve Loop(1) = {1,2,3,4};
Plane Surface(1) = {1};
Transfinite Curve {1,3} = n+1;
Transfinite Curve {2,4} = nt+1;
Transfinite Surface {1};
out[] = Extrude {0,0,h} { Surface{1}; Layers{1}; };
Physical Surface("BORE", 1) = {out[5]};
Physical Volume("SOLID", 2) = {out[1]};
Mesh.SecondOrderLinear = 0;
Mesh.Binary = 0;

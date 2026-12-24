`xfoil/`: polars from MIT's XFOIL 6.99 (https://web.mit.edu/drela/Public/web/xfoil/xfoil6.99.tgz), compiled in double
precision, at Re 1e6 with 160 panels. `n2412_split`: Ncrit 5 on top and 11 below; `n2412_wake`: a wake of 2.5 chords.

`import/`: project files of xflr5 and flow5, written field by field after the programs' own source code. They are not
files saved by the programs themselves: `*_all` hold every kind of object, `*_polar` hold plane polars.
`e387.dat` comes from the XFoil 6.97 distribution's `runs/`
directory (Mark Drela, GNU GPL, the same licence as Foiley).

#!/bin/sh

echo RUN FLINT DOUBLE BOX
time bin/FIRE6 -c examples/doubleboxrp --calc flint
echo RUN SYMBOLICA DOUBLE BOX
time bin/FIRE6 -c examples/doubleboxrp --calc symbolica
echo RUN FERMAT DOUBLE BOX
time bin/FIRE6 -c examples/doubleboxrp --calc fermat


echo RUN FLINT DOUBLE BOX HIGH
time bin/FIRE6 -c examples/doubleboxrp_high --calc flint
echo RUN SYMBOLICA DOUBLE BOX HIGH
time bin/FIRE6 -c examples/doubleboxrp_high --calc symbolica
echo RUN FERMAT DOUBLE BOX HIGH
time bin/FIRE6 -c examples/doubleboxrp_high --calc fermat


echo RUN FLINT VERTEX
time bin/FIRE6 -c examples/v2l --calc flint
echo RUN SYMBOLICA VERTEX
time bin/FIRE6 -c examples/v2l --calc symbolica
echo RUN FERMAT VERTEX
time bin/FIRE6 -c examples/v2l --calc fermat


echo RUN FLINT VERTEX HIGH
time bin/FIRE6 -c examples/v2l_high --calc flint
echo RUN SYMBOLICA VERTEX HIGH
time bin/FIRE6 -c examples/v2l_high --calc symbolica
echo RUN FERMAT VERTEX HIGH
time bin/FIRE6 -c examples/v2l_high --calc fermat


echo RUN FLINT BANANA
time bin/FIRE6 -c examples/bananaUnequal --calc flint
echo RUN SYMBOLICA BANANA
time bin/FIRE6 -c examples/bananaUnequal --calc symbolica
echo RUN FERMAT BANANA
time bin/FIRE6 -c examples/bananaUnequal --calc fermat


echo RUN FLINT FOURLOOP
time bin/FIRE6 -c examples/family7cut1_public --calc flint
echo RUN SYMBOLICA FOURLOOP
time bin/FIRE6 -c examples/family7cut1_public --calc symbolica
echo RUN FERMAT FOURLOOP
time bin/FIRE6 -c examples/family7cut1_public --calc fermat

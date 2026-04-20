
#############################################################################################
# This shell script generates simulation, real data analysis codes and job submission files #
#############################################################################################

cd /Users/heecheolchung/Dropbox/MATLAB/TraceRatio19/Simulation/

############################
#      Simulation          #
############################
#----------------------------------------------------------------
# Discriminant analysis via trace regularization (sparse version)
#----------------------------------------------------------------

# Matlab code generation
for i in {2..100}; do cp dtr_sim1.m "dtr_sim$i.m"; done

for i in $(ls -1 dtr_sim*.m);
do
STR=$i
SUBSTR=$(echo $STR | cut -d'.' -f 1)
SUBSTR1=$(echo $SUBSTR | cut -d '_' -f 2)
SUBSTR2=$(echo $SUBSTR1 | cut -d 'm' -f 2)
echo $SUBSTR2
sed -i.bak "s/irep = 1/irep = $SUBSTR2/" $i
done

# Job submission file generation
for i in {2..100}; do cp dtr_sub1.sh "dtr_sub$i.sh"; done

for i in $(ls -1 dtr_sub*.sh);
do
STR=$i
SUBSTR=$(echo $STR | cut -d'.' -f 1)
SUBSTR1=$(echo $SUBSTR | cut -d '_' -f 2)
SUBSTR2=$(echo $SUBSTR1 | cut -d 'b' -f 2)
echo $SUBSTR2
sed -i.bak "s/dtr_sim1.m/dtr_sim$SUBSTR2.m/" $i
done




#--------------------------------------------------------------------
# Discriminant Analysis via Trace regularization (non-sparse version)
#--------------------------------------------------------------------
# Matlab code generation
for i in {2..100}; do cp ndtr_sim1.m "ndtr_sim$i.m"; done

for i in $(ls -1 ndtr_sim*.m);
do
STR=$i
SUBSTR=$(echo $STR | cut -d'.' -f 1)
SUBSTR1=$(echo $SUBSTR | cut -d '_' -f 2)
SUBSTR2=$(echo $SUBSTR1 | cut -d 'm' -f 2)
echo $SUBSTR2
sed -i.bak "s/irep = 1/irep = $SUBSTR2/" $i
done

# Job submission file generation
for i in {2..100}; do cp ndtr_sub1.sh "ndtr_sub$i.sh"; done

for i in $(ls -1 ndtr_sub*.sh);
do
STR=$i
SUBSTR=$(echo $STR | cut -d'.' -f 1)
SUBSTR1=$(echo $SUBSTR | cut -d '_' -f 2)
SUBSTR2=$(echo $SUBSTR1 | cut -d 'b' -f 2)
echo $SUBSTR2
sed -i.bak "s/ndtr_sim1.m/ndtr_sim$SUBSTR2.m/" $i
done



for h in $(ls -1 ndtr_sub*.sh)
do
qsub $h
done





##########################
#     Real data          #
##########################
#----------------------------------------------------------------
# Discriminant analysis via trace regularization (sparse version)
#----------------------------------------------------------------

# Matlab code generation
for i in {2..50}; do cp sdtr_real1.m "sdtr_real$i.m"; done

for i in $(ls -1 sdtr_real*.m);
do
STR=$i
SUBSTR=$(echo $STR | cut -d'.' -f 1)
SUBSTR1=$(echo $SUBSTR | cut -d '_' -f 2)
SUBSTR2=$(echo $SUBSTR1 | cut -d 'l' -f 2)
echo $SUBSTR2
sed -i.bak "s/irep = 1/irep = $SUBSTR2/" $i
done

# Job submission file generation
for i in {2..50}; do cp sdtr_sub1.sh "sdtr_sub$i.sh"; done

for i in $(ls -1 sdtr_sub*.sh);
do
STR=$i
SUBSTR=$(echo $STR | cut -d'.' -f 1)
SUBSTR1=$(echo $SUBSTR | cut -d '_' -f 2)
SUBSTR2=$(echo $SUBSTR1 | cut -d 'b' -f 2)
echo $SUBSTR2
sed -i.bak "s/sdtr_real1.m/sdtr_real$SUBSTR2.m/" $i
done


#----------------------------------------------------------------
# Discriminant analysis via trace regularization (non-sparse version)
#----------------------------------------------------------------

# Matlab code generation
for i in {2..50}; do cp ndtr_real1.m "ndtr_real$i.m"; done

for i in $(ls -1 ndtr_real*.m);
do
STR=$i
SUBSTR=$(echo $STR | cut -d'.' -f 1)
SUBSTR1=$(echo $SUBSTR | cut -d '_' -f 2)
SUBSTR2=$(echo $SUBSTR1 | cut -d 'l' -f 2)
echo $SUBSTR2
sed -i.bak "s/irep = 1/irep = $SUBSTR2/" $i
done

# Job submission file generation
for i in {2..50}; do cp ndtr_sub1.sh "ndtr_sub$i.sh"; done

for i in $(ls -1 ndtr_sub*.sh);
do
STR=$i
SUBSTR=$(echo $STR | cut -d'.' -f 1)
SUBSTR1=$(echo $SUBSTR | cut -d '_' -f 2)
SUBSTR2=$(echo $SUBSTR1 | cut -d 'b' -f 2)
echo $SUBSTR2
sed -i.bak "s/ndtr_real1.m/ndtr_real$SUBSTR2.m/" $i
done



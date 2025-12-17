
#include "loadComp.h"
#include "math.h"



namespace SpeedGene {
	

//constructor
LoadComp::LoadComp()
: alleles(NULL), markerNames(NULL), 
markers(NULL),availM(NULL),  mapPeople(NULL),  people(NULL), startM(0),
numPerson(0), numMarker(0), numLoad(0)
{
}


LoadComp::~LoadComp()
{
	//clean
	for(int i=0; i<numLoad; i++)
	{  
		if(!memPriority)
		{
			delete[] markers[i];
		}else
		{	
			delete dataC[i];
		}
		delete[] alleles[i];
		
	}
	for (int j = 0; j<numPerson; j++) 
	{
		delete people[j];
	}
	delete[] alleles;
	if(!memPriority)
	{	delete[] markers;
	}else
	{	delete[] dataC;
	}
	delete markerNames;
	delete[] availM;
	delete mapPeople;
	delete[] people;
}



int LoadComp::load(const string& fam, const string& mfile, const bool memoryPriority)
{  
	int retValue=0;
	memPriority = memoryPriority;
	ifstream family(fam.data());
	ifstream marker(mfile.data(), ios::in | ios::binary);
	if(!family.is_open() || !marker.is_open())
	{  
		if (!family.is_open())
		{	cerr << "Cannot open file "<< fam << endl;
		}
		if (!marker.is_open())
		{
		    cerr << "Cannot open file "<< mfile << endl;
		}
		
		if (family.is_open())
		{	family.close();
		}
		
		if (marker.is_open())
		{	marker.close();
		}
		
		retValue = -1;
		return retValue;
		
	}else
	{  
		cout<<"Loading..."<<endl;
		//clean up space if reload another dataset
		if ( numLoad != 0)
		{  
			//clean
			for(int i=0; i<numLoad; i++)
			{  
				if(!memoryPriority)
				{
					delete[] markers[i];
				}else
                		{
                        		delete dataC[i];
                		}

				delete[] alleles[i];
				
			}
			for (int j = 0; j<numPerson; j++) 
			{
				delete people[j];
			}
			delete[] alleles;
			if(!memoryPriority)
			{	delete[] markers;
			}else
			{	delete[] dataC;
			}
			delete markerNames;
			delete[] availM;
			delete mapPeople;
			delete[] people;
			
			
			
			//set to 0
			numPerson	= 0;
			numMarker	= 0;
			numLoad		= 0;
			startM		= 0;
			alleles		= NULL;
			markers		= NULL;
			people		= NULL;
			markerNames	= NULL;
			availM		= NULL;
			mapPeople	= NULL;
			dataC		= NULL;
			
			
		}
		
		if(!family.eof())
		{   numMarker = 0;
			//read in the marker names
			markerNames = new map<string, int>;
			string markerName; 
			string markerLine;
			getline(family, markerLine);  
			size_t startpos = 0;
			size_t pos = markerLine.find(' '); 
			
			while(pos!=string::npos )
			{ 
				markerName = markerLine.substr(startpos, (pos-startpos));
				
				numMarker++;
				(*markerNames)[markerName]=numMarker;
				startpos=pos+1;
				pos=markerLine.find(' ', pos+1);
			}
		}else
		{
			cerr <<"The pedigree file is empty!"<<endl;
			return -2;
		}
		//end pedigree if
		
		
		if(!marker.eof())
		{  
			//initialize
			numPerson   = 0;
			numLoad     = numMarker;
			startM	    = 0;
			alleles	    = new char*[numMarker];
			// create structures to store marker information
			if(!memoryPriority)
			{
				markers  = new char*[numMarker];
			}
			availM   = new bool[numMarker];
			mapPeople = new map<string, int>;
			for(int i=0; i<numMarker; i++)
			{   
				alleles[i]    = new char[2];	
				alleles[i][0] = '0';
				alleles[i][1] = '0';
			}
			
			
			
			//read in marker info
			for(int i=0; i<numMarker; i++)
			{  
				marker.read((&(alleles[i][0])), 1);
				if (checkReadBits(marker) < 0) {
					return -3;
				}
			} 
			
			for(int i=0; i<numMarker; i++)
			{  
				marker.read((&(alleles[i][1])), 1);
				if (checkReadBits(marker) < 0) {
					return -4;
				}
			}
			
			marker.ignore(1);//ignore the space
			if (checkReadBits(marker) < 0) {
				return -5;
			}
			
			
			//read in the number of person
			char nP[16];
			marker.read(nP, 16);
			if (checkReadBits(marker) < 0) {
				return -6;
			}
			numPerson = atoi(nP);
			marker.ignore(1);
			if (checkReadBits(marker) < 0) {
				return -7;
			}
			cout<<"Number of People: "<<numPerson<<endl;
			cout << "Number of markers: " << numMarker <<endl;
			
			// construct markers 
			for(int i=0; i<numMarker; i++)
			{  
				if( !memoryPriority)
				{
					markers[i] = new char[numPerson];
					for (int j=0; j<numPerson; j++) {
						markers[i][j] = 'N';
					}
				}
				availM[i]  = false;
			}
			
			
			
			
			
			
			
			
			
			//***************************** read in the marker location table **************//
			char numMarkerBitPer[4];
			marker.read(numMarkerBitPer, 4);
			if (checkReadBits(marker) < 0) {
				return -8;
			}
			int markerBitPer = atoi(numMarkerBitPer);
			// cout << "markerBitPer: "<< markerBitPer <<endl;
			int markerByte = (int)(ceil(markerBitPer/8.0));
			if( !memoryPriority)
			{
			
				marker.ignore(markerByte*numMarker);
				
				//******************************* start to read in markers *********************
			
				int alg1count = 0;
				int alg2count = 0;
				int alg3count = 0;
			
			
				//if algorithm 1, we can calculate the number of bytes to ignore for each marker
				int numChar = (int)ceil(numPerson/4.0);
			
				//if algorithm 2, we calculate firs
			
				int bitPer = (int)(ceil(log(numPerson)/log(2)));
				int byteForBitPer2 = (int)ceil(3*bitPer/8.0);
				int resForBitPer2 = byteForBitPer2*8 - bitPer*3;
			
				//if algorithm 3, we the calculate
				int byteForBitPer3 = (int)ceil((numPerson+2*bitPer)/8.0);
				int resForBitPer3 = byteForBitPer3*8 - numPerson-bitPer*2;
			
			
				for (int j=0; j < numMarker; j++) 
				{   
					
					// find which algorithm is used to compress 
					int allbits[8];
					
					char whichAlg;
					marker.read(&whichAlg,1);
					if (checkReadBits(marker) < 0) {
						return -9;
					}
				
					BITS2 b;
					b = *(BITS2*)(&whichAlg);
				
					allbits[0] = b.bits1;
					allbits[1] = b.bits2;
					allbits[2] = b.bits3;
					allbits[3] = b.bits4;
					allbits[4] = b.bits5;
					allbits[5] = b.bits6;
					allbits[6] = b.bits7;
					allbits[7] = b.bits8;
				
			
				
					if (allbits[0]==0 && allbits[1]==1)
					{  
						alg1count++;
						//********************* Algorithm I: binary encoding **************//
						int ansAlg1 = applyAlg1(numChar, j, marker);
						if (ansAlg1 != 0) 
						{	  
							retValue = -10;	
							return retValue;
							
						}
						
						availM[j]=true;
						
					}else if (allbits[0]==1 && allbits[1]==0)
					{  
						alg2count++;
						
						//********************* Algorithm II: Compressed using subject indices **************//
						int ansAlg2 = applyAlg2(j, marker, bitPer, byteForBitPer2, resForBitPer2);
						if (ansAlg2 != 0) 
						{	  
							retValue = -11;	
							return retValue;
						}
						
						availM[j] = true;
						
						
					}else if (allbits[0]==1 && allbits[1]==1)
					{   
						alg3count++;
						
						//********************* Algorithm III: Compressed using binary encoding and subject indices**************
						int ansAlg3 = applyAlg3(j, marker, bitPer, byteForBitPer3, resForBitPer3);
						if (ansAlg3 != 0) 
						{	  
							retValue = -12;	
							return retValue;
						}
						
						availM[j] = true;
						
						
					}else	 
					{       
						cerr << "**************** There is no such algorithm number ! **********"<<endl;
						retValue = -13;
						return retValue;
					}
					
					
				
				
				}//end for all markers
				cout << "Number of loaded markers " << numLoad <<endl;
				cout << "Number of subjects : " <<numPerson <<endl;
				cout << "Number of markers with algorithm 1: "<<alg1count <<endl;
				cout << "Number of markers with algorithm 2: "<<alg2count <<endl;
				cout << "Number of markers with algorithm 3: "<<alg3count <<endl;	
		

			}else //memPriority==TRUE
			{
				// reading in the marker location table to calculate the number of bytes needed for each marker
				cout<<"Starting loading in the table"<<endl;
				unsigned int *markerLength = new unsigned int[numMarker];
				unsigned int previous = 0;
				for(int i = 0; i< numMarker; i++)
				{	bool markerLoc[markerBitPer];
					for(int j = 0; j < markerByte; j++)
					{	bool allbits3[8];		
						readOneByte(marker, allbits3);
						for(int m = 0; m < 8; m++)
						{	if( j*8+m < markerBitPer)
							{	markerLoc[j*8+m] = allbits3[m];
							}
						}
					}
					unsigned int tempp = getLocationR(markerLoc, markerBitPer);
					if ( i >= 1)
					{	markerLength[i-1] = tempp - previous;
					}
					previous = tempp;
					if(tempp < 0 )
					{ 	return -14;
					}
				}
					
				// reading in the compressed data file
				cout <<"Reading in the compressed data"<<endl;
				dataC = new vector<char>*[numMarker];
				for(int i = 0; i < numMarker-1; i++)
				{	dataC[i] = new vector<char>(markerLength[i], '\0');
					for(unsigned int j=0; j < markerLength[i]; j++)
					{	
						marker.read(&(dataC[i]->at(j)), 1);
					}
				}
				dataC[numMarker-1] = new vector<char>;
				dataC[numMarker-1]->push_back('\0'); 
				marker.read(&(dataC[numMarker-1]->at(0)), 1);
				while(!marker.eof())
				{
					dataC[numMarker-1]->push_back('\0');
					marker.read(&(dataC[numMarker-1]->at(dataC[numMarker-1]->size()-1)), 1);
				}
				dataC[numMarker-1]->pop_back();
				delete[] markerLength;
				cout << "Number of loaded markers " << numLoad <<endl;
				cout << "Number of subjects : " <<numPerson <<endl;
			}//end reading marker in
			
			
			
			
			
			//read in the pedigree info and constructs person map
			int i = 0;
			people	 = new person*[numPerson];
			while (!family.eof()&&isgraph(family.peek())!=0)
			{   
				people[i] = new person;
				people[i]->index=i;
				getline(family, people[i]->pid, ' ');
				getline(family, people[i]->iid, ' ');
				getline(family, people[i]->fid, ' ');
				getline(family, people[i]->mid, ' ');
				family.get(people[i]->sex);
				family.ignore(1);
				family.get(people[i]->aff);
				
				char rest[3];
				family.getline(rest, 3);
				string temptog(people[i]->pid);
				string dott(".");
				temptog.append(dott);
				temptog.append(people[i]->iid);
				
				(*mapPeople)[temptog]=i+1;
				i++;
				
			}//end for all subjects for reading pedigree info
			
			if( i  != numPerson)
			{	cerr << "The number of subjects in the pedigree file is not equal to the number in the binary file!"<<endl;
				return -15;
			}
			
		}else {
			cerr << "Error: the marker file is empty!"<<endl;
			return -16;
		}
		//end marker if
        
		family.close();
		marker.close();
		
		
	}//end else
	return retValue;
}


int LoadComp::load(const string& fam, const string& mfile, const int totalSec, const int sec)
{  
   int retValue=0;
   if(memPriority)
   {       cerr <<"This function is not available for the memPriority=TRUE option!"<<endl;
           return -17;
   }
	
   ifstream family(fam.data());
   ifstream marker(mfile.data(), ios::in | ios::binary);
   if(!family.is_open() || !marker.is_open())
   {  
	   if (!family.is_open())
	   {	cerr << "Cannot open file "<< fam << endl;
	   }
	   if (!marker.is_open())
	   {
		   cerr << "Cannot open file "<< mfile << endl;
	   }
	   
	   if (family.is_open())
	   {	family.close();
	   }
	   
	   if (marker.is_open())
	   {	marker.close();
	   }
	   
	   retValue = -18;
	   return retValue;
	   
   }else
   {   cout<<"Loading..."<<endl;
	   //clean up space if reload another dataset
	   if ( numLoad != 0)
	   { 
		   //clean
		   for(int i=0; i<numLoad; i++)
		   {  
			   delete[] markers[i];
			   delete[] alleles[i];
			   
		   }
		   for (int j = 0; j<numPerson; j++) 
		   {
			   delete people[j];
		   }
		   delete[] alleles;
		   delete[] markers;
		   delete markerNames;
		   delete[] availM;
		   delete mapPeople;
		   delete[] people;
		   
		   
		   //set to 0
		   numPerson	= 0;
		   numMarker	= 0;
		   numLoad		= 0;
		   startM		= 0;
		   alleles		= NULL;
		   markers		= NULL;
		   people		= NULL;
		   markerNames	= NULL;
		   availM		= NULL;
		   mapPeople	= NULL;
		   
		   
	   }
	   if(!family.eof())
       {       
		   //read in the marker names
		   markerNames= new map<string, int>;
	       string markerName; 
		   string markerLine;
		   getline(family, markerLine);  
		   size_t startpos = 0;
           size_t pos = markerLine.find(' '); 
		 
   	       while(pos!=string::npos )
		   {
			   markerName = markerLine.substr(startpos, (pos-startpos));
               (*markerNames)[markerName]=numMarker+1;
		       numMarker++;
		       startpos = pos+1;
               pos = markerLine.find(' ', pos+1);
           }
	   }else
	   {
		   cerr <<"The pedigree file is empty!"<<endl;
		   return -19;
	   }
	   //end pedigree if
	   
	   //check section value
	   if ( sec > totalSec) {
		   retValue = -20;
		   cerr <<" ************ The section number is greater than the total number of sections!"<<endl;
		   return retValue;
	   }
	   
	   int numMarkeratLeast = numMarker/totalSec;
       int res = numMarker - numMarkeratLeast*totalSec;

       if(sec > res)
       {  numLoad = numMarkeratLeast;
          startM = (numMarkeratLeast+1)*res+(numMarkeratLeast)*(sec-res-1);
       }else
       {  numLoad = numMarkeratLeast+1;
          startM = (numMarkeratLeast+1)*(sec-1);
       }
	   

	  
	   if(!marker.eof())
	   { 
		   //initialize
		   alleles		= new char*[numMarker];
		   for(int i = 0; i < numMarker; i++)
		   {  alleles[i] = new char[2];			
		   }
		   
		   //read in marker info
		   for(int i = 0; i < numMarker; i++)
		   {   marker.read((&(alleles[i][0])), 1);
			   if (checkReadBits(marker) < 0) {
				   return -21;
			   }
		   } 
		   
		   for(int i = 0; i < numMarker; i++)
		   {  
			   marker.read((&(alleles[i][1])), 1);
			   if (checkReadBits(marker) < 0) {
				   return -22;
			   }
		   }
		   
		   marker.ignore(1);//ignore the space
		   if (checkReadBits(marker) < 0) {
			   return -23;
		   }
		   
		   
		   //read in the number of person
		   char nP[16]; 
		   marker.read(nP, 16);
		   if (checkReadBits(marker) < 0) {
			   return -24;
		   }
		   numPerson = atoi(nP);
		   marker.ignore(1);
		   if (checkReadBits(marker) < 0) {
			   return -25;
		   }
		   cout<<"Number of People: "<<numPerson<<endl;
		   cout << "Number of markers: " << numMarker <<endl;
		   
		   
		   
		   //construct the data structures
		   markers		= new char*[numLoad];
		   availM		= new bool[numMarker];
		   mapPeople	= new map<string, int>;
		   people		= new person*[numPerson];
		   
		   for(int i = 0; i < numLoad; i++)
		   {   availM[i]  = false;
			   markers[i] = new char[numPerson];
		   }
		   
		   
		   //***************************** read in the marker location table **************//
		   char numMarkerBitPer[4];
		   marker.read(numMarkerBitPer, 4);
		   if (checkReadBits(marker) < 0) {
			   return -26;
		   }
		   int markerBitPer = atoi(numMarkerBitPer);
		   int markerByte = (int)(ceil(markerBitPer/8.0));
		   marker.ignore(startM*markerByte);
		   if (checkReadBits(marker) < 0) {
			   return -27;
		   }
		   
		   bool* markerLoc = new bool[markerBitPer];
		   
		   for (int i = 0; i < markerByte; i++) 
		   {	  
			   bool allbits2[8];
			   readOneByte(marker, allbits2);
			   
			   for (int m = 0; m < 8; m++) 
			   {  
				   if ( i*8+m < markerBitPer) 
				   {
					   markerLoc[i*8+m] = allbits2[m];
					   
				   }
				   
			   }
			   
		   }
		   int markerLocInt = getLocationR(markerLoc, markerBitPer);
		   if (markerLocInt < 0) {
			   return -28;
		   }
		   // ignore the rest of the table
		   marker.ignore((numMarker-startM-1)*markerByte);
		   if (checkReadBits(marker) < 0) {
			   return -29;
		   }
		   
		   //********************************* start to ignore sec-1 markers ********************************** 
		   marker.ignore(markerLocInt);
		   if (checkReadBits(marker) < 0) {
			   return -30;
		   }
		   
		   
		   //********************************** start to load sec markers *********************//
		   // read in the markers to be loaded
		   int alg1count = 0;
		   int alg2count = 0;
		   int alg3count = 0;
		   
		   //if algorithm 1, we can calculate the number of bytes to ignore for each marker
		   int numChar = (int)ceil(numPerson/4.0);
		   
		   //if algorithm 2, we calculate first
		   int bitPer = (int)(ceil(log(numPerson)/log(2)));
		   int byteForBitPer2 = (int)ceil(3*bitPer/8.0);
		   int resForBitPer2 = byteForBitPer2*8 - bitPer*3;
		   
		   //if algorithm 3, we then calculate
		   int byteForBitPer3 = (int)ceil((numPerson+2*bitPer)/8.0);
		   int resForBitPer3 = byteForBitPer3*8 - numPerson-bitPer*2;
		   
		   for(int j=0; j<numLoad; j++)
		   {  
			   // find which algorithm is used to compress
			   char whichAlg;
			   marker.read(&(whichAlg),1);
			   if (checkReadBits(marker) < 0) {
				   return -31;
			   }
			   
			   int markerNumber = (startM + j);
			   
			   BITS2 b;
			   b = *(BITS2*)(&whichAlg);
			   int allbits[8];
			   allbits[0] = b.bits1;
			   allbits[1] = b.bits2;
			   allbits[2] = b.bits3;
			   allbits[3] = b.bits4;
			   allbits[4] = b.bits5;
			   allbits[5] = b.bits6;
			   allbits[6] = b.bits7;
			   allbits[7] = b.bits8;
			   
			   
			   if (allbits[0]==0 && allbits[1]==1)
			   {  
				   alg1count++;
				   
				   //********************* Algorithm I: binary encoding **************//
				   
				   int ansAlg1 = applyAlg1(numChar, j, marker);
				   if (ansAlg1 != 0)
				   {   retValue = -32;
					   cerr <<"Error "<<ansAlg1<<": when reading marker "<<j<<" using algorithm I!"<<endl;
					   
					   return retValue;
					   
				   }
				   
			   }else if (allbits[0]==1 && allbits[1]==0)
			   {  
				   alg2count++;
				   
				   //********************* Algorithm II: Compressed using subject indices **************//
				   
				   int ansAlg2 = applyAlg2(j, marker, bitPer, byteForBitPer2, resForBitPer2);
				   if (ansAlg2 != 0)
				   {   retValue = -33;
					   cerr <<"Error "<<ansAlg2<<": when reading marker "<<j<<" using algorithm II!"<<endl;
					   
					   return retValue;
				   }
				   
				   
			   }else if (allbits[0]==1 && allbits[1]==1)
			   {   
				   alg3count++;
				   
				   //********************* Algorithm III: Compressed using binary encoding and subject indices**************
				   int ansAlg3 = applyAlg3(j, marker, bitPer, byteForBitPer3, resForBitPer3);
				   if (ansAlg3 != 0)
				   {       
					   retValue = -34;
					   cerr <<"Error "<<ansAlg3<<": when reading marker "<<j<<" using algorithm III!"<<endl;
					   return retValue;
				   }
				   
				   
			   }else
			   {   cerr << "**************** There is no such algorithm number ! **********"<<endl;
				   retValue = -35;
				   return retValue;
				   
			   }
			   
			   availM[startM+j]=true;
			   markerNumber++ ;
		   }//end for reading in markers
		   
		   cout << "Number of markers: " << numMarker <<endl;
		   cout << "Number of loaded markers " << numLoad <<endl;
		   cout << "Number of subjects : " <<numPerson <<endl;
		   cout << "Number of markers with algorithm 1: "<<alg1count <<endl;
		   cout << "Number of markers with algorithm 2: "<<alg2count <<endl;
		   cout << "Number of markers with algorithm 3: "<<alg3count <<endl;
		   
		   //read in the pedigree info and constructs person map
		   int i = 0;
		   while(!family.eof()&&isgraph(family.peek())!=0)
		   {  
			   people[i] = new person;
			   people[i]->index=i;
			   getline(family, people[i]->pid, ' ');
			   getline(family, people[i]->iid, ' ');
			   getline(family, people[i]->fid, ' ');
			   getline(family, people[i]->mid, ' ');
			   family.get(people[i]->sex);
			   family.ignore(1);
			   family.get(people[i]->aff);
			   
			   char rest[3];
			   family.getline(rest, 3);
			   string temptog(people[i]->pid);
			   string dott(".");
			   temptog.append(dott);
			   temptog.append(people[i]->iid);
			   
			   (*mapPeople)[temptog]=i+1;
			   i++;
			   
		   }//end while for all subjects
		   if( i  != numPerson)
		   {	cerr << "The number of subjects in the pedigree file is not equal to the number in the binary file!"<<endl;
			   return -36;
		   }
		   
	   }else//end marker if
       {
		   cerr << "Error: the marker file is empty!"<<endl;
		   return -37;
		   
	   }
	   family.close();
	   marker.close();
	   

   }//end else
   
   return retValue;
   
}

/* Return all the marker information avaialable for the individual with the id given, NULL is returned if the element is not found
   @id 
   @allele: 1 indicated minor alleles count, 2 indicated major alleles count
*/

int LoadComp::genotype_forSubj(const string& iid, const string& pid, const int allele, vector<int>& retGenotypes)
{   
 	if(memPriority)
	{	cerr <<"This function is not available for the memPriority option"<<endl;
		return -38;
	} 
	string temptog(pid);
	string dott(".");
	temptog.append(dott);
	temptog.append(iid);
	
	//ofstream out22("testout.bin");
	int ind = -1 ;
	if(mapPeople->count(temptog)>0)
	{  ind=(*mapPeople)[temptog]-1;
       	   for(int i=0; i<numLoad; i++)
	   {
		   if(allele == 1)
		   {  
			   char t[1]; 
			   t[0] = markers[i][ind];
			   retGenotypes.push_back(atoi(t));
	       }else if(allele==2)
	       { 
			   char t[1];
			   if(markers[i][ind] == '0')
			   {  
				   t[0] ='2';
				   retGenotypes.push_back(atoi(t));
			   }else if(markers[i][ind] == '1')
			   {   
				   t[0] = '1';
				   retGenotypes.push_back(atoi(t));
			   }else if(markers[i][ind] == '2')
			   {  
				   t[0] = '0';
				   retGenotypes.push_back(atoi(t));
		     
			   }else if (markers[i][ind] == '3')
			   {  
				   t[0] = '3';
				   retGenotypes.push_back(atoi(t));
			   }else {
			
				   cerr << "The character in the markers matrix at index " << i << " for subject ind "
				 << ind <<" could not be recognized. "<<endl;
				   return (-39);
				 
			 
			   }


          }else
		  {  cerr<<"The input for parameter allele is not recognized!"<<endl;
			  return (-40);
		  }
        
       }
	}else
	{   cerr <<"There is no subject with pid: "<<pid<<" id: "<<iid<<"exists in the memory!"<<endl;
		return (-41);
	}
     return 0;   
}







/* Return all the marker information for the marker with the name given for its minor allele type
   @markerName 
*/
int LoadComp::get_allGenotype(const string& markerName, vector<int>& retGenotypes)
{   
	if(!memPriority)
	{
		int ind = -1;
    		if( markerNames->count(markerName) >0 )
		{ 	 ind =  (*markerNames)[markerName] -1;
      			 if (availM[ind]==true) {
		  		 for(int i=0; i<numPerson; i++)
		  		 {  	 char t[1];
			  		 t[0] = markers[ind-startM][i];
			  		 retGenotypes.push_back(atoi(t));  
		  		 }
	  		 }else {
		  		 cerr <<"The marker "<<markerName<<" has not been loaded into the memory!"<<endl;
		  		 return (-42);
	  		 }

       
		}else
		{  
			cerr <<"There is no marker with name "<<markerName <<"exists in the memory!"<<endl;
			return (-43);	
		}
	}else
	{	int ind = -1;
		if ( markerNames->count(markerName) >0 )
                {      	        ind =  (*markerNames)[markerName] -1;
				
				BITS2 b;
                                b = *(BITS2*)(&(dataC[ind]->at(0)));
				int allbits[8];
                                allbits[0] = b.bits1;
                                allbits[1] = b.bits2;
                                allbits[2] = b.bits3;
                                allbits[3] = b.bits4;
                                allbits[4] = b.bits5;
                                allbits[5] = b.bits6;
                                allbits[6] = b.bits7;
                                allbits[7] = b.bits8;
				
				if (allbits[0]==0 && allbits[1]==1)
                                {
                                        
                                        //********************* Algorithm I: binary encoding **************//
                                       int numChar = (int)ceil(numPerson/4.0); 
				       int ansAlg1 = applyAlg1Mem(numChar, ind, retGenotypes);
                                        if (ansAlg1 != 0)
                                        {
                                                return -44;

                                        }


                                }else if (allbits[0]==1 && allbits[1]==0)
                                {
                                       

                                        //********************* Algorithm II: Compressed using subject indices **************//
                                        int bitPer = (int)(ceil(log(numPerson)/log(2)));
                     	 	        int byteForBitPer2 = (int)ceil(3*bitPer/8.0);
                       	 	        int resForBitPer2 = byteForBitPer2*8 - bitPer*3;
				        int ansAlg2 = applyAlg2Mem(ind, bitPer, byteForBitPer2, resForBitPer2, retGenotypes);
                                        if (ansAlg2 != 0)
                                        {
                                                return -45;
                                        }



                                }else if (allbits[0]==1 && allbits[1]==1)
                                {

                                        //********************* Algorithm III: Compressed using binary encoding and subject indices**************
					int bitPer = (int)(ceil(log(numPerson)/log(2)));
					int byteForBitPer3 = (int)ceil((numPerson+2*bitPer)/8.0);
                        		int resForBitPer3 = byteForBitPer3*8 - numPerson-bitPer*2;
                                        int ansAlg3 = applyAlg3Mem(ind, bitPer, byteForBitPer3, resForBitPer3, retGenotypes);
                                        if (ansAlg3 != 0)
                                        {
                                                return -46;
                                        }



                                }else
                                {
                                        cerr << "**************** There is no such algorithm number ! **********"<<endl;
                                        return -47;
                                }

			
			 
		}else
		{	cerr <<"There is no marker with name "<<markerName <<"exists in the memory!"<<endl;
                        return (-48);
                }
	}
	return 0;
}







/* Returned the ids of the probands in the order of the marker array returned by get_allGenotype method
*/
int LoadComp::get_allSubjectId(vector<string>& retSubjects)
{   
	map<string, int>::iterator it;
    for(it=mapPeople->begin(); it!=mapPeople->end(); it++)
	{	
		retSubjects.push_back(it->first);
	}
	return 0;
}

/* Return the marker information for the marker with the name given and the individual with the id given for its minor allele type
   @markerName 
   @id
*/

int LoadComp::get_marker(const string& markerName, const string& iid, const string& pid)
{   

	if(memPriority)
	{	cerr <<"This function is not available for the memPriority=TRUE option!"<<endl;
		return -49;
	}

	int ind = -1;
	string temptog(pid);
	string dott(".");
	temptog.append(dott);
	temptog.append(iid);
	
	int ans = 0;
	int pind = -1;
	if( markerNames->count(markerName) >0 && mapPeople->count(temptog)>0 )
	{   ind = (*markerNames)[markerName];
		pind = (*mapPeople)[temptog];
		if (availM[ind-1]==true) {
			char t[1];
			t[0] = markers[ind-1-startM][pind-1];
			ans = atoi(t);
		}else {
			cerr <<"The marker "<<markerName<<" has not been loaded into the memory!"<<endl;
			ans = -50;
		}

		
	}else
	{   cerr << "There is no marker with name "<<markerName<<" or no subject with pid: "<<pid<<" id: "<<iid<<" in the memory!"<<endl;
		ans = -51;;
	}
	return ans;
}


/*returns the corresponding marker's major allels and minor allele
 return @ index 0 is the minor allele
          index 1 is the major allele
		  NULL if the marker is not found
*/
int LoadComp::alleleTypes(const string& markerName, vector<int>& retAlleles)
{   
    int ind=-1;
	if( markerNames->count(markerName) > 0 )
	{   ind	   = (*markerNames)[markerName]-1;
		if (availM[ind] == true) {
			char t[1];
			t[0]   = alleles[ind-startM][0];
			retAlleles.push_back(atoi(t));
			t[0]   = alleles[ind-startM][1];
			retAlleles.push_back(atoi(t));
		}else {
			cerr <<"The marker "<<markerName<<" has not been loaded into the memory!"<<endl;
			return -52;
		}

		
	}else
	{   cerr << "There is no such marker with name "<<markerName<<" in the memory!"<<endl;
		return -53;
	}
	return 0;
}



void LoadComp::get_subjects(const string& pid)
{  
   cout<<"Ids of the probands in pedigree "<<pid<<" are: "<<endl;
   for(int i=0; i<numPerson; i++)
   {  person* temp = people[i];
      if(pid.compare(temp->pid)==0)
	  {   
		  cout<<temp->pid<<"."<<temp->iid<<" ";

	  }
	  
   }
   cout<<endl;
}
      





int LoadComp::get_person(const string& iid, const string& pid, person& retPerson)
{   
    string temptog(pid);
	string dott(".");
	temptog.append(dott);
	temptog.append(iid);
	
	int ind = -1;
	if( mapPeople->count(temptog) >0)
	{  ind=(*mapPeople)[temptog]-1;
       retPerson = *(people[ind]);
	}else
	{   cerr << "The subject with pid: "<<pid<<" id: "<<iid<<" is not found!"<<endl;
		return -54;
	}
	return 0;

}





unsigned int LoadComp::getLocationR(const bool* const index, const int bitPer)
{   unsigned int ans = 0;
	if (index == NULL)
	{	cerr <<"Cannot convert binary number to digit number, null array found!"<<endl;
		return (-55);
	}
	for (int i = 0; i < bitPer; i++) 
	{
		if(index[i] == true)
		{   ans = ans + (unsigned int)(pow(2, bitPer-1-i));
		}
	}
	return (ans);
}






int LoadComp::applyAlg1(const int numChar, const int markerj, ifstream& marker)
{	
	int ans = 0;
	for(int i=0; i<numChar; i++)
	{ 
		char tempaa[2];
		marker.read(&tempaa[0],1); 
		if (checkReadBits(marker) < 0)
		{ 
			return -56;
		}
		unsigned char temp = tempaa[0];
		
		BITS2 b2;
		b2= *(BITS2*)(&temp); 
		
		if(i*4<numPerson)
		{  if((unsigned int)(b2.bits1)==0 && (unsigned int)(b2.bits2)==0)
		{  markers[markerj][i*4]='0';
		}else if((unsigned int)(b2.bits1)==0 && (unsigned int)(b2.bits2)==1)
		{  markers[markerj][i*4]='1';
		}else if((unsigned int)(b2.bits1)==1 && (unsigned int)(b2.bits2)==0)
		{  markers[markerj][i*4]='2';
		}else if((unsigned int)(b2.bits1)==1 && (unsigned int)(b2.bits2)==1)
		{  markers[markerj][i*4]='3';
		}else
		{  cerr<<"the binary string is not recognized"<<endl;
			ans = -57;
		}
		}
		
		if(i*4+1<numPerson)
		{  if((unsigned int)(b2.bits3)==0 && (unsigned int)(b2.bits4)==0)
		{  markers[markerj][i*4+1]='0';
		}else if((unsigned int)(b2.bits3)==0 && (unsigned int)(b2.bits4)==1)
		{  markers[markerj][i*4+1]='1';
		}else if((unsigned int)(b2.bits3)==1 && (unsigned int)(b2.bits4)==0)
		{  markers[markerj][i*4+1]='2';
		}else if((unsigned int)(b2.bits3)==1 && (unsigned int)(b2.bits4)==1)
		{  markers[markerj][i*4+1]='3';
		}else
		{  cerr<<"the binary string is not recognized"<<endl;
			ans = -58;
		}
		}
		
		if(i*4+2<numPerson)
		{  if((unsigned int)(b2.bits5)==0 && (unsigned int)(b2.bits6)==0)
		{  markers[markerj][i*4+2]='0';
		}else if((unsigned int)(b2.bits5)==0 && (unsigned int)(b2.bits6)==1)
		{  markers[markerj][i*4+2]='1';
		}else if((unsigned int)(b2.bits5)==1 && (unsigned int)(b2.bits6)==0)
		{  markers[markerj][i*4+2]='2';
		}else if((unsigned int)(b2.bits5)==1 && (unsigned int)(b2.bits6)==1)
		{  markers[markerj][i*4+2]='3';
		}else
		{  cerr<<"the binary string is not recognized"<<endl;
			ans = -59;
		}
		}
		
		if(i*4+3<numPerson)
		{  if((unsigned int)(b2.bits7)==0 && (unsigned int)(b2.bits8)==0)
		{  markers[markerj][i*4+3]='0';
		}else if((unsigned int)(b2.bits7)==0 && (unsigned int)(b2.bits8)==1)
		{  markers[markerj][i*4+3]='1';
		}else if((unsigned int)(b2.bits7)==1 && (unsigned int)(b2.bits8)==0)
		{  markers[markerj][i*4+3]='2';
		}else if((unsigned int)(b2.bits7)==1 && (unsigned int)(b2.bits8)==1)
		{  markers[markerj][i*4+3]='3';
		}else
		{  cerr<<"the binary string is not recognized"<<endl;
			ans = -60;
		}
		}
		
	}//end for for all numChar
	return (ans);
	
}

int LoadComp::applyAlg1Mem(const int numChar, const int markerj, vector<int>& retGenotypes)
{	int ans = 0;
	for(int i = 0; i < numChar; i++)
	{	BITS2 b2 = *(BITS2*)((&dataC[markerj]->at(1+i)));

                if(i*4<numPerson)
                {  if((unsigned int)(b2.bits1)==0 && (unsigned int)(b2.bits2)==0)
                {  	retGenotypes.push_back(0);
                }else if((unsigned int)(b2.bits1)==0 && (unsigned int)(b2.bits2)==1)
                {  	retGenotypes.push_back(1);
                }else if((unsigned int)(b2.bits1)==1 && (unsigned int)(b2.bits2)==0)
                { 	retGenotypes.push_back(2);
                }else if((unsigned int)(b2.bits1)==1 && (unsigned int)(b2.bits2)==1)
                {	retGenotypes.push_back(3);
                }else
                {  cerr<<"the binary string is not recognized"<<endl;
                        ans = -61;
                }
                }
	
		if(i*4+1<numPerson)
                {  if((unsigned int)(b2.bits3)==0 && (unsigned int)(b2.bits4)==0)
                {  	retGenotypes.push_back(0);
                }else if((unsigned int)(b2.bits3)==0 && (unsigned int)(b2.bits4)==1)
                {	retGenotypes.push_back(1);
                }else if((unsigned int)(b2.bits3)==1 && (unsigned int)(b2.bits4)==0)
                {	retGenotypes.push_back(2);
                }else if((unsigned int)(b2.bits3)==1 && (unsigned int)(b2.bits4)==1)
                { 	retGenotypes.push_back(3);
                }else
                {  cerr<<"the binary string is not recognized"<<endl;
                        ans = -62;
                }
                }

                if(i*4+2<numPerson)
                {  if((unsigned int)(b2.bits5)==0 && (unsigned int)(b2.bits6)==0)
                {	retGenotypes.push_back(0);
                }else if((unsigned int)(b2.bits5)==0 && (unsigned int)(b2.bits6)==1)
                { 	retGenotypes.push_back(1);
                }else if((unsigned int)(b2.bits5)==1 && (unsigned int)(b2.bits6)==0)
                { 	retGenotypes.push_back(2);
                }else if((unsigned int)(b2.bits5)==1 && (unsigned int)(b2.bits6)==1)
                {	retGenotypes.push_back(3);
                }else
                {  cerr<<"the binary string is not recognized"<<endl;
                        ans = -63;
                }
                }

                if(i*4+3<numPerson)
                {  if((unsigned int)(b2.bits7)==0 && (unsigned int)(b2.bits8)==0)
                {	retGenotypes.push_back(0);
                }else if((unsigned int)(b2.bits7)==0 && (unsigned int)(b2.bits8)==1)
                {	retGenotypes.push_back(1);
                }else if((unsigned int)(b2.bits7)==1 && (unsigned int)(b2.bits8)==0)
                {	retGenotypes.push_back(2);
                }else if((unsigned int)(b2.bits7)==1 && (unsigned int)(b2.bits8)==1)
                { 	retGenotypes.push_back(3);
                }else
                {  cerr<<"the binary string is not recognized"<<endl;
                        ans = -64;
                }
                }

	}//end for all numChar
	return (ans);
}





int LoadComp::applyAlg2(const int markerj, ifstream& marker, const int bitPer, const int byteForBitPer, const int resForBitPer)
{
	int ans = 0;
	bool allNum[byteForBitPer*8];
	// read in the numbers of subjects with each genotype
	for (int i = 0; i < byteForBitPer; i++) 
	{	  
		
		bool temp[8];
		ans = readOneByte(marker, temp);
		if (ans < 0)
		{	cerr <<"Error when reading marker information encoded using algorithm II!"<<endl;
			return -65;
		}
		
		for (int s = 0; s<8; s++) 
		{
			allNum[i*8+s] = temp[s];
		}
		
	}
	
	
	
	// find the number of each kind of subjects
	int nHete = getLocationR(allNum, bitPer);
	int nHomo = getLocationR(&(allNum[bitPer]), bitPer);
	int nMissing = getLocationR( &(allNum[bitPer*2]), bitPer);
	
	if (nHete < 0)
	{  return -66;
	}
	if (nHomo < 0)
	{
		return -67;
	}
	if (nMissing < 0)
	{
		return -68;
	}
	
	
	//cout << "Number of hete : "<< nHete <<"Number of homo : "<<nHomo <<"Number of missing "<< nMissing <<endl;
	int nAllBits = bitPer*(nHete+nHomo+nMissing);
	int nAllBitsLeft = nAllBits - resForBitPer;
	int nAllBytesLeft = (int)ceil(nAllBitsLeft/8.0);
	
	bool *markerBits;
	
	//the total number of bits storing indexes is greater than the bits for indexes stored in the first three bytes
	if (nAllBits > resForBitPer) 
	{
		markerBits = new bool[nAllBits];
		//read in the marker information
		for (int i = 0; i < resForBitPer; i++) 
		{    markerBits[i] = allNum[3*bitPer+i];
		}
		
		for (int i = 0; i < nAllBytesLeft; i++) 
		{	   
			bool temp[8];
			ans = readOneByte(marker, temp);
			if (ans < 0)
			{	cerr <<"Error when reading marker information encoded using algorithm II!"<<endl;
				return -69;
			}
			
			
			for (int s = 0; s < 8; s++) {
				if ( resForBitPer+i*8+s < nAllBits) 
				{	
					markerBits[resForBitPer+i*8+s] = temp[s];
				}
			}
			
		}
		
		
		
	}else {//nAllBits < = resForBitPer
		if (nAllBits > 0) 
		{
			markerBits = new bool[nAllBits];
			//read in the marker information
			for (int i = 0; i < nAllBits; i++) 
			{    markerBits[i] = allNum[3*bitPer+i];
				
			}
			
		}else { //nAllBits == 0
			markerBits = NULL;
		}
		
	}
	
	// Find the marker information
	for(int i = 0; i < numPerson; i++)
	{   
		markers[markerj][i] = '0';
	}
	
	
	// Subjects with heterzygous genotype
	for (int i = 0; i < nHete; i++) 
	{   int temp = getLocationR(&(markerBits[i*bitPer]), bitPer);
		if (temp < 0)
		{   return -70;
		}
		markers[markerj][temp] = '1';
	}
	
	
	// Subjects with homozygous genotype
	for (int i = 0; i < nHomo; i++) 
	{   int temp = getLocationR(&(markerBits[bitPer*nHete+i*bitPer]), bitPer);
		if (temp < 0)
		{	return -71;
		}
		markers[markerj][temp] = '2';
		
	}
	
	// Subjects with missing genotype
	for (int i = 0; i < nMissing; i++) 
	{   int temp = getLocationR(&(markerBits[bitPer*(nHete+nHomo)+bitPer*i]), bitPer);
		if (temp < 0)
		{
			return -72;
		}
		markers[markerj][temp] = '3';
		
	}
	
	if (nAllBits > 0)
	{
		delete[] markerBits;
	}
	return ans;
	
}


int LoadComp::applyAlg2Mem(const int markerj, const int bitPer, const int byteForBitPer, const int resForBitPer, vector<int>& retGenotypes)
{	int ans = 0;
	bool allNum[byteForBitPer*8];
        // read in the numbers of subjects with each genotype
	if(byteForBitPer > dataC[markerj]->size())
	{	cerr <<"Error in applying algorithm 2 to obtain the marker information"<<endl;
		return -73;
	}
        for (int i = 0; i < byteForBitPer; i++)
        {
		BITS2 b;
		b = *(BITS2*)(&(dataC[markerj]->at(1+i)));
		int allbits[8];
		allbits[0] = b.bits1;
        	allbits[1] = b.bits2;
       		allbits[2] = b.bits3;
       		allbits[3] = b.bits4;
     		allbits[4] = b.bits5;
       	 	allbits[5] = b.bits6;
       		allbits[6] = b.bits7;
        	allbits[7] = b.bits8;
		

                for (int s = 0; s<8; s++)
                {
                        allNum[i*8+s] = (bool)(allbits[s]);
                }

        }	

	// find the number of each kind of subjects
        int nHete = getLocationR(allNum, bitPer);
        int nHomo = getLocationR(&(allNum[bitPer]), bitPer);
        int nMissing = getLocationR( &(allNum[bitPer*2]), bitPer);

        if (nHete < 0)
        {  return -74;
        }
        if (nHomo < 0)
        {
                return -75;
        }
        if (nMissing < 0)
        {
                return -76;
        }



        int nAllBits = bitPer*(nHete+nHomo+nMissing);
        int nAllBitsLeft = nAllBits - resForBitPer;
        int nAllBytesLeft = (int)ceil(nAllBitsLeft/8.0);
        bool *markerBits;
	
	//the total number of bits storing indexes is greater than the bits for indexes stored in the first three bytes
        if (nAllBits > resForBitPer)
        {
                markerBits = new bool[nAllBits];
		if(nAllBytesLeft + byteForBitPer+1 != (dataC[markerj]->size())) 
		{	cerr <<"Error when returning marker information loaded into memory using algorithm II!"<<endl;
			return -77;
		}
                //read in the marker information
                for (int i = 0; i < resForBitPer; i++)
                {    markerBits[i] = allNum[3*bitPer+i];
                }

                for (int i = 0; i < nAllBytesLeft; i++)
                {
			BITS2 b;
                	b = *(BITS2*)(&(dataC[markerj]->at(1+byteForBitPer+i)));
                	int allbits[8];
               		allbits[0] = b.bits1;
                	allbits[1] = b.bits2;
                	allbits[2] = b.bits3;
                	allbits[3] = b.bits4;
                	allbits[4] = b.bits5;
                	allbits[5] = b.bits6;
                	allbits[6] = b.bits7;
                	allbits[7] = b.bits8;

                        for (int s = 0; s < 8; s++) {
                                if ( resForBitPer+i*8+s < nAllBits)
                                {
                                        markerBits[resForBitPer+i*8+s] = (bool)(allbits[s]);
                                }
                        }

                }

        }else {//nAllBits < = resForBitPer
	if (nAllBits > 0)
                {
                        markerBits = new bool[nAllBits];
                        //read in the marker information
                        for (int i = 0; i < nAllBits; i++)
                        {    markerBits[i] = allNum[3*bitPer+i];

                        }

                }else { //nAllBits == 0
                        markerBits = NULL;
                }

        }

	//find marker information
	//char* markersTemp = new char[numPerson];
	for(int i = 0; i < numPerson; i++)
	{	
		retGenotypes.push_back(0);
	}
	for (int i = 0; i < nHete; i++)
        {   int temp = getLocationR(&(markerBits[i*bitPer]), bitPer);
                if (temp < 0)
                {   return -78;
                }
		retGenotypes.at(temp) = 1;
        }


        // Subjects with homozygous genotype
        for (int i = 0; i < nHomo; i++)
        {   int temp = getLocationR(&(markerBits[bitPer*nHete+i*bitPer]), bitPer);
                if (temp < 0)
                {       return -79;
                }
		retGenotypes.at(temp) = 2;

        }

        // Subjects with missing genotype
        for (int i = 0; i < nMissing; i++)
        {   int temp = getLocationR(&(markerBits[bitPer*(nHete+nHomo)+bitPer*i]), bitPer);
                if (temp < 0)
                {
                        return -80;
                }
		retGenotypes.at(temp) = 3;

        }

	if (nAllBits > 0)
	{	delete[] markerBits;
	}
	return ans;
}


int LoadComp::applyAlg3(const int markerj, ifstream& marker, const int bitPer, const int byteForBitPer, const int resForBitPer)
{
	int ans = 0;
	
	bool allNum[byteForBitPer*8];
	
	// read in the heterozygous subjects and the numbers of subjects with other genotype
	for (int i = 0; i < byteForBitPer; i++) 
	{	  
		bool temp[8];
		ans = readOneByte(marker, temp);
		if (ans < 0)
		{	cerr <<"Error when reading marker information encoded using algorithm III!"<<endl;
			return -81;
		}
		
		for (int s = 0; s<8; s++) 
		{
			allNum[i*8+s] = temp[s];
		}
		
	}
	
	
	// find the subjects with heterozygous genotype
	for(int i = 0; i < numPerson; i++)
	{	  
		if ( allNum[i]==true)
		{     markers[markerj][i] = '1';
			
		}else //(allNum[i] == false)
		{     markers[markerj][i] = '0';
			
		}
	}
	
	// find the number of subjects with homozygous genotype
	int nHomo = getLocationR(&(allNum[numPerson]), bitPer);
	int nMissing = getLocationR(&(allNum[numPerson+bitPer]), bitPer);
	if (nHomo < 0)
	{
		return -82;
	}
	if (nMissing < 0)
	{
		return -83;
	}
	
	int nAllBits = bitPer*(nHomo+nMissing);
	int nAllBitsLeft =0;
	int nAllBytesLeft = 0;
	bool* markerBits ;
	
	
	if (nAllBits > resForBitPer) 
	{
		nAllBitsLeft  = nAllBits - resForBitPer;
		nAllBytesLeft = (int)ceil(nAllBitsLeft/8.0);
		markerBits    = new bool[nAllBits];
		
		//read in the marker information
		for (int i = 0; i < resForBitPer; i++) 
		{    markerBits[i] = allNum[numPerson+2*bitPer+i];
			
		}
		
		for (int i = 0; i < nAllBytesLeft; i++) 
		{	
			bool temp[8];
		    ans = readOneByte(marker, temp);
			if (ans < 0)
			{	cerr <<"Error when reading marker information encoded using algorithm III!"<<endl;
				return -84;
			}

			for (int s = 0; s < 8; s++) {
				if ( resForBitPer+i*8+s < nAllBits) 
				{	
					markerBits[resForBitPer+i*8+s] = temp[s];
				}
			}
			
			
		}
	}else //nAllBits <= resForBitPer)/
	{
		if (nAllBits > 0) {
			markerBits    = new bool[nAllBits];
			//read in the marker information
			for (int i = 0; i < nAllBits; i++) 
			{    markerBits[i] = allNum[numPerson+2*bitPer+i];
				
			}
		}else { //nAllBits == 0
			markerBits = NULL;
		}
		
	}
	
	
	// Subjects with homozygous genotype
	
	for (int i = 0; i < nHomo; i++) 
	{   int temp = getLocationR(&(markerBits[i*bitPer]), bitPer);
		if (temp < 0)
		{	return -85;
		}
		markers[markerj][temp] = '2';
	}
	
	// Subjects with missing genotype
	for (int i = 0; i < nMissing; i++) 
	{   int temp = getLocationR(&(markerBits[bitPer*(nHomo)+bitPer*i]), bitPer);
		if (temp < 0)
		{	return -86;
		}
		markers[markerj][temp] = '3';
		
	}
	
	if (nAllBits > 0)
	{
		delete[] markerBits;
	}
	return ans;
}


int LoadComp::applyAlg3Mem(const int markerj, const int bitPer, const int byteForBitPer, const int resForBitPer, vector<int>& retGenotypes)
{	int ans = 0;

	bool allNum[byteForBitPer*8];

        // read in the heterozygous subjects and the numbers of subjects with other genotype
        if(byteForBitPer > dataC[markerj]->size())
	{	cerr <<"Error when returning the marker information encoded using algorithm III!"<<endl;
		return -87;
	}
        for (int i = 0; i < byteForBitPer; i++)
        {
		 BITS2 b;
                b = *(BITS2*)(&(dataC[markerj]->at(1+i)));
                int allbits[8];
                allbits[0] = b.bits1;
                allbits[1] = b.bits2;
                allbits[2] = b.bits3;
                allbits[3] = b.bits4;
                allbits[4] = b.bits5;
                allbits[5] = b.bits6;
                allbits[6] = b.bits7;
                allbits[7] = b.bits8;


                for (int s = 0; s<8; s++)
                {
                        
                        allNum[i*8+s] = (bool)(allbits[s]);
                }


        }


	// find the subjects with heterozygous genotype
        for(int i = 0; i < numPerson; i++)
        {
                if ( allNum[i]==true)
                {     retGenotypes.push_back(1);

                }else //(allNum[i] == false)
                {     retGenotypes.push_back(0);

                }
        }

	// find the number of subjects with homozygous genotype
        int nHomo = getLocationR(&(allNum[numPerson]), bitPer);
        int nMissing = getLocationR(&(allNum[numPerson+bitPer]), bitPer);
        if (nHomo < 0)
        {
                return -88;
        }
        if (nMissing < 0)
        {
                return -89;
        }

        int nAllBits = bitPer*(nHomo+nMissing);
        int nAllBitsLeft =0;
        int nAllBytesLeft = 0;
        bool* markerBits ;


        if (nAllBits > resForBitPer)
        {
                nAllBitsLeft  = nAllBits - resForBitPer;
                nAllBytesLeft = (int)ceil(nAllBitsLeft/8.0);
                markerBits    = new bool[nAllBits];

                //read in the marker information
                for (int i = 0; i < resForBitPer; i++)
                {    markerBits[i] = allNum[numPerson+2*bitPer+i];

                }

		if( (nAllBytesLeft+byteForBitPer + 1) !=  (dataC[markerj]->size() ))
		{	cerr <<"Error when returning marker information encoded using algorithm III!"<<endl;
			cerr <<"nAllBytesLeft:"<<nAllBytesLeft<<" bytesForBitPer:"<<byteForBitPer<< "dataC[j] size:"<< dataC[markerj]->size()<<endl;
			return -90;
		}
                for (int i = 0; i < nAllBytesLeft; i++)
                {
			BITS2 b;
	                b = *(BITS2*)(&(dataC[markerj]->at(1+byteForBitPer+i)));
        	        int allbits[8];
               		allbits[0] = b.bits1;
                	allbits[1] = b.bits2;
                	allbits[2] = b.bits3;
                	allbits[3] = b.bits4;
                	allbits[4] = b.bits5;
                	allbits[5] = b.bits6;
                	allbits[6] = b.bits7;
                	allbits[7] = b.bits8;


                        for (int s = 0; s < 8; s++) {
                                if ( resForBitPer+i*8+s < nAllBits)
                                {
                                        markerBits[resForBitPer+i*8+s] = (bool)(allbits[s]);
                                }
                        }


                }
        }else //nAllBits <= resForBitPer)/
	 {
                if (nAllBits > 0) {
                        markerBits    = new bool[nAllBits];
                        //read in the marker information
                        for (int i = 0; i < nAllBits; i++)
                        {    markerBits[i] = allNum[numPerson+2*bitPer+i];

                        }
                }else { //nAllBits == 0
                        markerBits = NULL;
                }

        }


        // Subjects with homozygous genotype

        for (int i = 0; i < nHomo; i++)
        {   int temp = getLocationR(&(markerBits[i*bitPer]), bitPer);
                if (temp < 0)
                {       return -91;
                }
                //markersTemp[temp] = '2';
		retGenotypes.at(i) = 2;
        }

        // Subjects with missing genotype
        for (int i = 0; i < nMissing; i++)
        {   int temp = getLocationR(&(markerBits[bitPer*(nHomo)+bitPer*i]), bitPer);
                if (temp < 0)
                {       return -92;
                }
		retGenotypes.at(temp) = 3;

        }

        if (nAllBits > 0)
        {
                delete[] markerBits;
        }
        return ans;
	
}


int LoadComp::readOneByte(ifstream& in, bool* retArray)
{
	char temp;
	in.read(&temp,1); 
	if (checkReadBits(in) < 0)
	{ 
		return -93;
	}
	
	BITS2 b;
	b= *(BITS2*)(&temp);
	int allbits[8];
	allbits[0] = b.bits1;
	allbits[1] = b.bits2;
	allbits[2] = b.bits3;
	allbits[3] = b.bits4;
	allbits[4] = b.bits5;
	allbits[5] = b.bits6;
	allbits[6] = b.bits7;
	allbits[7] = b.bits8;
	retArray[0] = (bool)(allbits[0]);
	retArray[1] = (bool)(allbits[1]);
	retArray[2] = (bool)(allbits[2]);
	retArray[3] = (bool)(allbits[3]);
	retArray[4] = (bool)(allbits[4]);
	retArray[5] = (bool)(allbits[5]);
	retArray[6] = (bool)(allbits[6]);
	retArray[7] = (bool)(allbits[7]);
	
	return 0;
	
}


int LoadComp::checkReadBits(const ifstream& in)
{	int ans = 0;
	if (in.eof() )
	{
		cerr <<"The end of the file is reached!"<<endl;
		ans = -94;
	}
	if (in.bad())
	{
		cerr <<"Error when reading the binary file!"<<endl;
		ans = -95;
	}
	return ans;
}
	

int LoadComp::print(ofstream& fout)
{	int ans = 0;
	if(!memPriority)
	{	fout <<endl;
        	for(int i = 0 ; i<numMarker; i++)
        	{       for(int j =0; j< numPerson; j++)
               	 	{   fout << markers[i][j];
                	}
                	fout <<endl;
        	}
        	fout <<endl;
        }else
	{	fout <<endl;
		int alg1num=0;
		int alg2num=0;
		int alg3num=0;
		for(int i = 0; i < numMarker; i++)
		{	vector<int> retGenotypes;
			BITS2 b;
			if(i%1000 ==0)
			{	cout << " marker "<<i<<" ";
			}
                        b = *(BITS2*)(&((dataC[i])->at(0)));
			int allbits[8];

                        allbits[0] = b.bits1;
                        allbits[1] = b.bits2;
                        allbits[2] = b.bits3;
                        allbits[3] = b.bits4;
                        allbits[4] = b.bits5;
                        allbits[5] = b.bits6;
                        allbits[6] = b.bits7;
                        allbits[7] = b.bits8;
		
			if (allbits[0]==0 && allbits[1]==1)
                        {

                         //********************* Algorithm I: binary encoding **************//
                        	int numChar = (int)ceil(numPerson/4.0);
                                int ansAlg1 = applyAlg1Mem(numChar, i, retGenotypes);
                                 if (ansAlg1 != 0)
                                 {
                                        return -96;

                                  }
				alg1num++;

                         }else if (allbits[0]==1 && allbits[1]==0)
 			 {

				alg2num++;
                         //********************* Algorithm II: Compressed using subject indices **************//
                                  int bitPer = (int)(ceil(log(numPerson)/log(2)));
                                  int byteForBitPer2 = (int)ceil(3*bitPer/8.0);
                                  int resForBitPer2 = byteForBitPer2*8 - bitPer*3;
                                  int ansAlg2 = applyAlg2Mem(i, bitPer, byteForBitPer2, resForBitPer2, retGenotypes);
                                  if (ansAlg2 != 0)
                                   {
                                        return -97;
                                   }

                         }else if (allbits[0]==1 && allbits[1]==1)
	 		 {
                           //********************* Algorithm III: Compressed using binary encoding and subject indices**************
				   alg3num++;
				   int bitPer = (int)(ceil(log(numPerson)/log(2)));
                                   int byteForBitPer3 = (int)ceil((numPerson+2*bitPer)/8.0);
                                   int resForBitPer3 = byteForBitPer3*8 - numPerson-bitPer*2;
                                   int ansAlg3 = applyAlg3Mem(i, bitPer, byteForBitPer3, resForBitPer3, retGenotypes);
                                   if (ansAlg3 != 0)
                                   {
                                        return -98;
                                   }

                          }else
                          {
                                   cerr << "**************** There is no such algorithm number ! **********"<<endl;
                                   return -99;
                                
			  }
			  vector<int>::iterator it;
			  for(it = retGenotypes.begin(); it < retGenotypes.end(); it++)
			  {	   fout << (*it);

			  }
			  fout << endl;

		}//for numMarker
		cout << endl;
		cout << "Number of markers with algorithm 1: "<<alg1num <<endl;
                cout << "Number of markers with algorithm 2: "<<alg2num <<endl;
                cout << "Number of markers with algorithm 3: "<<alg3num <<endl;
	}//if memPriority
	return ans;	
}

}

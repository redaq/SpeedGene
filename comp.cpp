#include "comp.h"


namespace SpeedGene {
	

//Constructor
Comp::Comp():
num(0), numPerson(0), alleleCount(NULL), alleleInd(NULL), numHomoAt0(NULL),  numHeter(NULL), numHomoAt1(NULL), numMissing(NULL), algAll(NULL), lineLength(NULL), bitPer(0)
{
}


//compress the file oldFile into a text file with pedigree information and a binary file with marker information
int Comp::compress(const string& oldFile, const string& famFile, const string& markerFile, const bool memoryPriority, const int numSNPsToStore)
{   
	ifstream old(oldFile.data(), ifstream::in);
	ofstream newfam(famFile.data());
    	ofstream mfile(markerFile.data(), ios::out | ios::binary);
	int retv = 0;
	
   
	if(!old.is_open() || !newfam.is_open() || !mfile.is_open() )
    	{   
	    	if (!old.is_open())
		{	cerr << "Cannot open the pedigree file!"<<endl;
		}
		if (!newfam.is_open())
		{	cerr << "Cannot open file to write!"<<endl;
		} 
		if (!mfile.is_open())
		{
			cerr << "Cannot open file to write binary information!"<<endl;
		}
	   
	    	if (old.is_open())
	    	{	old.close();
	    	}
		if(newfam.is_open())
		{	newfam.close();
		}
		if (mfile.is_open())
		{	mfile.close();
		}
	    	retv = -1;
	    	return retv;

   
	}else
	{
		if(!old.eof())
		{    
			//--------------------------------------------------------------------------- 
			// read in and write out the marker names
			//--------------------------------------------------------------------------- 
			//Read in marker names:Assume there are more than 1 markers
			//cout <<"Reading in marker names from the first line ..."<<endl;
			string markerName;
			num=0; 
			getline(old, markerName);
			int secondLine = old.tellg(); // secondLine equals the length of the first line containing the marker names
			//cout << "Second line "<<secondLine<<endl;
			if(checkReadBits(old)<0)
			{
				cerr <<"When reading marker information,Error found!"<<endl;
				return -2;
			}
			
			char *mName=(char*)markerName.data();
			char *pch;
			pch = strtok(mName, " ");
			while(pch!=NULL)
			{  	//cout<<pch<<endl;
				if(isgraph(pch[0])==0)
				{   cerr<<"When reading in the marker names, the token read in as marker is not a graphic char "<<pch[0]<<"-"<<pch<<"-"<<endl;
					return (-3);
				}
				newfam<<pch<<" ";
				pch = strtok(NULL, " ");
				num++;
			}
			newfam<<endl;
			cout<<"The number of Markers is "<<num<<endl;
			
			//---------------------------------------------------------------------------
			// Initilizing private variables
			//--------------------------------------------------------------------------- 
			numPerson=0;
			bitPer = 0;
			//vector<char> *markersOrig=new vector<char>[num];
			
			//count the number of alleles for each allele type
			alleleCount = new int*[num];
			
			//record the allele indicated by the counter
			alleleInd = new char*[num];
			
			//record the major and minor allele types for each marker
			//index 0 refers to the minor allele indicated, index 1 refers to the major allele indicated	 
			
			for(int i=0; i<num; i++)
			{   	alleleCount[i]    = new int[2];
				alleleCount[i][0] = 0;
				alleleCount[i][1] = 0;
				
				alleleInd[i]      = new char[2];
				alleleInd[i][0]   = '0';
				alleleInd[i][1]   = '0';
			}
			
			// To record the number of each genotype for each marker
			numHomoAt0    = new int[num];
			numHeter      = new int[num];
			numHomoAt1    = new int[num];
			numMissing    = new int[num];
			algAll	      = new int[num];
			lineLength    = new vector<int>;
			
			for(int i = 0; i < num; i++)
			{	numHomoAt0[i]  = 0;
				numHomoAt1[i]  = 0;
				numHeter[i]    = 0;
				numMissing[i]  = 0;
				algAll[i]	   = 0;
			}
			
			//--------------------------------------------------------------------------- 
			//read in the data for the first time to find major and minor alleles
			// write pedigree information to famFile
			//---------------------------------------------------------------------------  
			
	
			int ans = getMajorAlleles(old, newfam);
			if ( ans < 0){
				cerr << "Error "<<ans<<": error found in function getMajorAlleles!"<<endl;
				retv = -4;
				return (retv);
			}
			cout << "get Major Alleles finished"<<endl;
			
			//--------------------------------------------------------------------------
			//write to the marker file
			//--------------------------------------------------------------------------
			
			//------ 1. Write major and minor allele types to marker file -------------------------------------------------
			retv		   = writeAlleleTypeToMarkerFile(mfile);
			if (retv < 0)
			{	cerr << "Error "<<retv<<": in writing allele types to the marker file!"<<endl;
				return -5;
			}
			
			cout << "Write allele types finished "<<endl;
			//------ 2. Write table for quick access to marker file -------------------------------------------------
			
			bitPer	       = (int)(ceil(log(numPerson)/log(2)));
			long alg1need  = (long)ceil(2*numPerson/8.0);
			long alg1Total = alg1need * num;
			retv		   = writeTableToMarkerFile(mfile);
			if (retv < 0)
			{	cerr << "Error "<<retv<<": in writing table to the marker file!"<<endl;
				return -6;
			}
			cout << "write table finished"<<endl;
			
			//Write genotypes in binary to marker file
			//go to the beginning the pedigree file again to read in the alleles
			old.close();
			ifstream old2(oldFile.data());
			if (!old2.is_open())
			{	cerr << "Cannot open the pedigree file!"<<endl;
				return -7;
			}
			
			//cout << "In file position :"<<old.tellg()<<endl;
			
	
			
			
			
			//------ 3. write the maker information -------------------------------------------------
			getline(old2, markerName);
			if (old2.eof()) 
			{
				cout<<"END OF FILE"<<endl;
			}
			int numalg1 = 0;
			int numalg2 = 0;
			int numalg3 = 0;
			cout << "Writing to file..."<<endl;
			if (memoryPriority)
			{
			
			
				for(int i = 0; i < num; i++)
				{  
					if ( i%1000 == 0)
					{	cout <<" Marker: "<<i;
					}	
					int markerColumn = (*lineLength)[0] - 4*num + i*4;
					//cout << "MarkerColumn = "<<markerColumn<<endl;
				
				
					//Find algorithm for each marker
					int alg = algAll[i]; 
				
					if ( alg == 1 ) 
					{   	numalg1++;
						retv = writeInAlgI(old2, mfile, i,  markerColumn, secondLine);
						if (retv < 0)
						{	cerr << "Error "<<retv<<": in writing marker information to the marker file using algorithm I!"<<endl;
							return -8;
						}
					
					}else if ( alg == 2) 
					{
						numalg2++;
						retv = writeInAlgII(old2, mfile, i,  markerColumn, secondLine);
						if (retv < 0)
						{	cerr << "Error "<<retv<<": in writing marker information to the marker file using algorithm II!"<<endl;
							return -9;
						}
						
					}else
					{   	numalg3++;
						retv = writeInAlgIII(old2, mfile, i,  markerColumn, secondLine);
						if (retv < 0)
						{	cerr << "Error "<<retv<<": in writing allele types to the marker file using algorithm III!"<<endl;
							return -10;
						}
						
					}//end if alg==3
				
				
				}//end for loop for all markers
			}else //using the argument numSNPsToStore
			{	int numSNPsToStoreCP = numSNPsToStore;
				if(numSNPsToStore > num)
				{	numSNPsToStoreCP = num;
				}
				int numLoopLeast = (int)(num/numSNPsToStoreCP);
				int numLoopRest  = num - numLoopLeast*numSNPsToStoreCP;
				char** markerOrig = new char*[numSNPsToStoreCP];
				for (int countSNP = 0; countSNP < numSNPsToStoreCP; countSNP++) 
				{
					markerOrig[countSNP] = new char[numPerson*2];
					for (int countPerson = 0; countPerson < 2*numPerson; countPerson++) 
					{
						markerOrig[countSNP][countPerson] = '\0';
					}
				}
				for (int i=0; i<numLoopLeast; i++) 
				{	
					for (int countPerson = 0; countPerson < numPerson; countPerson++) 
					{	
						int whichSNP = numSNPsToStoreCP*i; // the starting index of the snp at the beginning of the chunk
						int markerColumn = (*lineLength)[countPerson] - 4*num + whichSNP*4;
						//cout << "marker Cylumn "<<markerColumn <<endl;
						//store the numSNPs using the following data structure
						if( countPerson == 0)
						{
						//cout << "second line "<<secondLine<<endl;

							int pointerPos = secondLine + markerColumn - 1;
							old2.seekg(pointerPos, ios::beg );
						//	cout << "**** file pos: "<<pointerPos<<endl;
						}else
						{	int pointerPos =  (*lineLength)[countPerson] - numSNPsToStoreCP*4+1;
							old2.seekg(pointerPos, ios::cur);
						//	cout << "**** file pos : "<<pointerPos <<endl;
						}
						int numToRead = 4*numSNPsToStoreCP;
						char aline[numToRead];
						old2.get(aline, numToRead);
						//cout <<"aline "<<aline<< " where at pos "<< old2.tellg() <<endl;
						if(checkReadBits(old2)<0)
						{
							cerr <<"When reading marker information and compressing using Algorithm II ,Error found!"<<endl;
							return -1;
						}
						for (int j = 0; j < numSNPsToStoreCP; j++) 
						{	int snpIndex =  j;
							markerOrig[snpIndex][countPerson*2] = aline[4*j];
							markerOrig[snpIndex][countPerson*2+1] = aline[4*j+2];
							if (aline[4*j]==' ' || aline[4*j+2] == ' ') 
							{
								cerr <<"The aline at index 4j or 4j+2 is a space!"<<endl;
							}
						}

					}// stored one section of SNPs
					// Compress this set of SNPs
					for (int j = 0; j < numSNPsToStoreCP; j++) 
					{
						int snpIndex = numSNPsToStoreCP*i + j;
						//Find algorithm for each marker
						int alg = algAll[snpIndex]; 
						
						if ( alg == 1 ) 
						{   numalg1++;
							retv = writeInAlgISpeed(old2, mfile, snpIndex, markerOrig[j]);
							if (retv < 0)
							{	cerr << "Error "<<retv<<": in writing marker information to the marker file using algorithm I!"<<endl;
								return -6;
							}
							
						}else if ( alg == 2) 
						{
							numalg2++;
							retv = writeInAlgIISpeed(old2, mfile, snpIndex, markerOrig[j]);
							if (retv < 0)
							{	cerr << "Error "<<retv<<": in writing marker information to the marker file using algorithm II!"<<endl;
								return -7;
							}
							
						}else
						{   numalg3++;
							retv = writeInAlgIIISpeed(old2, mfile, snpIndex, markerOrig[j]);
							if (retv < 0)
							{	cerr << "Error "<<retv<<": in writing allele types to the marker file using algorithm III!"<<endl;
								return -8;
							}
							
						}//end if alg==3
					}//finish compressing the sets of SNPs
				}// for numLoopLeast

				//for the rest of the SNPs
				for (int countPerson = 0; countPerson < numPerson; countPerson++) 
				{	
					int whichSNP = numSNPsToStoreCP*numLoopLeast; // the starting index of the snp at the beginning of the chunk
					int markerColumn = (*lineLength)[countPerson] - 4*num + whichSNP*4;
					//store the numSNPs using the following data structure
					if (countPerson == 0)
					{
						int pointerPos = secondLine + markerColumn - 1;
						old2.seekg(pointerPos, ios::beg );
						//cout << "**** file pos: "<<pointerPos<<endl;
					}else
					{	int pointerPos = (*lineLength)[countPerson] - 4*numLoopRest + 1;
						old2.seekg(pointerPos, ios::cur);
						//cout << "**** file pos : " <<pointerPos <<endl;
					}
					int numToRead = 4*numLoopRest;
					char aline[numToRead];
					old2.get(aline, numToRead); //need to search for the command, to read in the specified number of bytes
					for (int j = 0; j < numLoopRest; j++) 
					{	int snpIndex = j;
						markerOrig[snpIndex][countPerson*2] = aline[4*j];
						markerOrig[snpIndex][countPerson*2+1] = aline[4*j+2];
					}
				}//for the rest of the SNPs
				// Compress this set of SNPs
				for (int j = 0; j < numLoopRest; j++) 
				{
					int snpIndex = numSNPsToStoreCP*numLoopLeast + j;
					if (snpIndex > num) 
					{
						cerr << "Error: more number of SNPs than read in";
						return -6;
					}
				
					//Find algorithm for each marker
					int alg = algAll[snpIndex]; 
					
					if ( alg == 1 ) 
					{   numalg1++;
						retv = writeInAlgISpeed(old2, mfile, snpIndex, markerOrig[j]);
						if (retv < 0)
						{	cerr << "Error "<<retv<<": in writing marker information to the marker file using algorithm I!"<<endl;
							return -6;
						}
						
					}else if ( alg == 2) 
					{
						numalg2++;
						retv = writeInAlgIISpeed(old2, mfile, snpIndex, markerOrig[j]);
						if (retv < 0)
						{	cerr << "Error "<<retv<<": in writing marker information to the marker file using algorithm II!"<<endl;
							return -7;
						}
						
					}else
					{   numalg3++;
						retv = writeInAlgIIISpeed(old2, mfile, snpIndex, markerOrig[j]);
						if (retv < 0)
						{	cerr << "Error "<<retv<<": in writing allele types to the marker file using algorithm III!"<<endl;
							return -8;
						}
						
					}//end if alg==3
				}//finsh compressing the sets of SNPs
				for(int countSNP = 0; countSNP < numSNPsToStoreCP; countSNP++)
				{	delete[] markerOrig[countSNP];
				}
				delete[] markerOrig;
			} //end else if memory not priority
			cout << endl;	
			cout << "The number of subjects is :" << numPerson <<endl;
			cout << "The number of markers is: "<< num <<endl;
			cout << "The number of bytes per marker for plink : "<< alg1need <<endl;
			cout << "The size of file using PLINK is "<< alg1Total <<endl;
			cout << "The number of markers compressed using Alg 1: "<<numalg1<<endl;
			cout << "The number of markers compressed using Alg 2: "<<numalg2<<endl;
			cout << "The number of markers compressed using Alg 3: "<<numalg3<<endl;
			
			//-------------------------------------------------------------------------
			// clean the heap
			//-------------------------------------------------------------------------
			for( int i = 0; i < num; i++)
			{
				delete[] alleleCount[i];
				delete[] alleleInd[i];
			}
			delete[] alleleCount;
			delete[] alleleInd;
			
			delete[] numHomoAt0;
			delete[] numHeter;
			delete[] numHomoAt1;
			delete[] numMissing;
			
			delete[] algAll;
			delete lineLength;
			
			alleleCount = NULL;
			alleleInd   = NULL;
			num         = 0;
			numPerson   = 0;
			algAll      = NULL;
			numHomoAt0  = NULL;
			numHomoAt1  = NULL;
			numHeter    = NULL;
			numMissing  = NULL;
			lineLength  = NULL;
			bitPer	    = 0;
		 
			old2.close();
	
		}else
		{  cout<<"Warning: the input file is empty"<<endl;
		}
	   
     
		newfam.close();
		mfile.close();
		
   }
	return 0;
}












//Convert a digit number into binary number with length bitsNeed
bool* Comp::getLocation(const unsigned int numb, const int bitsNeed)
{       	
	bool* ans = new bool[bitsNeed];
	unsigned int total = numb;
	
	if (numb < 0) {
		cerr << "The location to be translated to binary number is smaller than 0!"<<endl;
		return NULL;
	}
	if (bitsNeed < 0) {
		cerr << "The number of bits needed to store the location is less than 0!"<<endl;
		return NULL;
	}
	
	unsigned int bitsNeedByNum = (unsigned int)(ceil(log(numb)/log(2)));
	if (bitsNeedByNum > bitsNeed) {
		cerr <<"The parameter bitsNeed is smaller than the number of bits needed to store the location!"<<endl;
		return NULL;
	}
	
	for( int i = bitsNeed-1; i >=0; i--)
	{	unsigned int old = total;
		total		  = (unsigned int)(total/2);
		ans[i]		  = false;
		unsigned int res = old - 2*total;
		if(res == 1)
		{ ans[i]	  = true;
		}
	}

	return ans;
}
	










// Find the major and minor allele types for each marker
int Comp::getMajorAlleles(ifstream &old, ofstream &newfam)
{		
	int ans =0;
	
	
	cout << "Read in marker information for each subject..."<<endl;
	while(!old.eof() && isgraph(old.peek())!=0)
	{  //Read in pedigree info and put in the new family file
		int oldLine = old.tellg();
		numPerson++;
		cout<<"Subject: "<<numPerson<<endl;
		string aline;
		getline(old, aline);
		//lineLength is the length of the line with a space at the end of the line
		// expect a space after the last character
		if(aline[aline.size()-1]!=' ')
		{  cerr << "The last character of each line is expected to be a space!"<<endl;
			return -11;
		}
		lineLength->push_back((int)old.tellg() - oldLine);  //lineLength equals the length of the lines starting from the second line
	
		//cout << "Line length is "<<(*lineLength)[temp]<<endl;	
		if(checkReadBits(old)<0)
		{
			cerr <<"When reading marker information and computing for major alleles ,Error found!"<<endl;
			return -12;
		}//expect a new line after the last line of the dataset
		
		char *tline = (char*)aline.data();
		char *pch2;
		int tempnum = 0;
		pch2        = strtok(tline, " ");
		while (tempnum <6)
		{  
			tempnum++;
			if(pch2==NULL )
			{   
				cerr<<"There is not enough pedigree info for this person!"<<endl;
				return (-13);
			}
			
			newfam << pch2 << " ";
			pch2 = strtok(NULL, " ");
			
		}
		newfam << endl;
		
		int numMarker     = 0; //num of markers have been read
		int checkGenotype = 0; 
		char* lastPch = 0;
		
		while(pch2 != NULL && numMarker < (num*2))
		{  
			if(isgraph(pch2[0])==0)
			{   cerr<<"When reading in the marker alleles, the character readin as marker is not a graphic character: "<<pch2[0]<<"-"<<pch2<<"-"<<endl;
				return (-14);
			}
			
			int dd = (numMarker/2); // indicate the marker index that is being read
			
			//markersOrig[dd].push_back((pch2[0]));
			
			if(pch2[0] != '0')
			{  
				if(alleleInd[dd][0]    == '0')
				{  
					alleleInd[dd][0]   = pch2[0];
					alleleCount[dd][0] = alleleCount[dd][0]+1; 
				}else if(alleleInd[dd][0] == pch2[0])  //strcmp(reinterpret_cast<const char*>(&alleleInd[dd][0]), reinterpret_cast<const char*>(&pch2))==0) //
				{  
					alleleCount[dd][0] = alleleCount[dd][0]+1;
				}else if(alleleInd[dd][1] == '0')
				{  
					alleleInd[dd][1]   = pch2[0];
					alleleCount[dd][1] = alleleCount[dd][1]+1;
				}else if(alleleInd[dd][1] == pch2[0])
				{  
					alleleCount[dd][1] = alleleCount[dd][1]+1;
				}else
				{   
					cerr << "There is a third allele " << pch2 <<" for marker "<<dd<<" for subject index "<<numPerson<<"!"<< endl;
					return (-15);
				}
			
			}// else the character is 0, meaning missing allele
			
			// check genotype
			// count the number of alleles at alleleInd[0] for each subject
			if(checkGenotype == 0)
			{   lastPch = pch2;
				checkGenotype++;
			}else { // have read two alleles for one marker
				// check genotype
				int countAllele = 0;
				if(lastPch[0] == alleleInd[dd][0])
				{  countAllele++;
				}
				if(pch2[0] == alleleInd[dd][0])
				{  countAllele++;
				}
				if(pch2[0] == '0' || lastPch[0] == '0')
				{  countAllele = 3;
				}
				
				if(countAllele == 0)
				{  numHomoAt1[dd]++;
				}else if(countAllele == 1 )
				{  numHeter[dd]++;
				}else if(countAllele == 2)
				{  numHomoAt0[dd]++;
				}else
				{  numMissing[dd]++;
				}
				checkGenotype = 0;
			}
			
			numMarker++;
			pch2 = strtok(NULL, " ");
		}//end while for reading marker for one person
		
		if(pch2 != NULL)
		{   cerr<<"There is extra marker information that hasn't been read in!"<<endl;
			return (-16);
		}
		if(numMarker < (num*2))
		{   cerr<<"There is a lack of marker information for subject at index "<<numPerson <<" !"<<endl;
			return (-17);
		}
		
	}//end while for reading the file
	
	if (numPerson == 0 )
	{	cerr << "There is no valid subject in the dataset!"<<endl;
		return (-18);
	}
	
	//determine the minor and major alleles
	for(int i=0; i<num; i++)
	{  
		if(alleleCount[i][0] < alleleCount[i][1])
		{   // do nothing
		}else   
		{   char tempp        =		alleleInd[i][0];
			alleleInd[i][0]   =		alleleInd[i][1];
			alleleInd[i][1]   =		tempp;
			int tem		  	  =		alleleCount[i][0];
			alleleCount[i][0] =		alleleCount[i][1];
			alleleCount[i][1] =		tem;
			int temppp		  =		numHomoAt0[i];
			numHomoAt0[i]     =		numHomoAt1[i];
			numHomoAt1[i]     =		temppp;
		}
	
	}
	
	return ans;
}






// Write the major and minor allele types to the marker file
int Comp::writeAlleleTypeToMarkerFile(ofstream& mfile)
{	
	double total = 0;		  
	
	//The first line in marker file is the minor alleles
	for(int i = 0;i < num;i++)
	{  
		mfile << alleleInd[i][0];
//		total = total+(double)(alleleCount[i][0]);
	} 
	
	//total = total/(2.0*(double)num*(double)numPerson);
	//cout<<"The average MAF is "<<total <<endl;
	
	//Then writes the major alleles
	for(int i=0;i<num;i++)
	{  mfile << alleleInd[i][1];
	} 
	
	mfile.write(" ",1);
	char numP[16];
	sprintf(numP, "%d", numPerson);
	mfile.write(numP,16);
	mfile.write(" ",1);
	
	return 0;
}






// Compute and write the table for quick access of each marker in the binary file
int Comp::writeTableToMarkerFile(ofstream &mfile)
{
	unsigned int alg1need  = (unsigned int)ceil(2*numPerson/8.0);
	unsigned int alg2need  = 0;
	unsigned int alg3need  = 0;
	int retv = 0;
//	cout << "START write Table "<<endl;	
	// To construct a table for parallel loading
	// needs to calculate the file size and the marker starting locations (in bytes)
	unsigned int* markerLocation = new unsigned int[num];
	// a indicator of the bytes that have written
	unsigned int bytesWritten = 0;
	for (int i = 0; i < num; i++) 
	{
 
		alg3need = (unsigned int)ceil((numPerson+bitPer*(numHomoAt0[i]+1+numMissing[i]+1))/8.0);	 
		
		alg2need = (unsigned int)(ceil((bitPer*(1+numHeter[i]+numHomoAt0[i]+1+numMissing[i]+1))/8.0));
		
		int alg  = 0;	
		if(alg1need <= alg2need && alg1need <=alg3need)
		{  alg = 1;
		}else if(alg2need <= alg1need && alg2need <=alg3need)
		{  alg = 2;
		}else
		{  alg = 3;
		}
		algAll[i] = alg;
		
		if (alg == 1) 
		{   markerLocation[i] = bytesWritten;
			bytesWritten = bytesWritten + alg1need + 1;
			
		}else if (alg == 2) 
		{
			markerLocation[i] = bytesWritten;
			bytesWritten = bytesWritten + alg2need + 1;
			
			
		}else //alg == 3
		{
			markerLocation[i] = bytesWritten;
			bytesWritten = bytesWritten + alg3need + 1;
			
			
		}
		
		
	}
	cout << "The size(bytes) for compressed marker information should be : " << bytesWritten <<endl;
	
	//write the table for marker location
	int markerBitPer = (int) (ceil(log(bytesWritten)/log(2)));
	char numMarkerBitPer[4]; // This stores the number of bits needed to store the index of the markers in the file
	sprintf(numMarkerBitPer, "%d", markerBitPer);
	cout << "markerBitPer: "<< markerBitPer <<endl;
	mfile.write(numMarkerBitPer, 4);
	
	int markerBytePer = (int) (markerBitPer/8.0);
	int markerRes = markerBitPer - markerBytePer *8;
	
	for (int i = 0; i < num; i++) 
	{   bool* markerWrite = getLocation(markerLocation[i], markerBitPer);
		if (markerWrite == NULL)
		{  
			cerr << "Null pointer returned by getLocation function!"<<endl;
			return (-21);
		}
		
		
		//write for each marker
		// ************************* For all genotypes
		for(int k = 0; k < (markerBytePer); k++)
		{	int pos = k*8;
			retv = writeOneByte(mfile,markerWrite, pos);
			if (retv < 0) {
				cerr <<"Error "<<retv <<": in writing one byte to marker file for the access table!"<<endl;
				return -22;
			}
		}
		
		
		if (markerRes!=0) 
		{
			bool rem[8];
			int pos = markerBytePer*8;
			for(int k = 0; k < markerRes; k++)
			{	
				rem[k] = markerWrite[pos+k];
			}
			for (int k= markerRes; k < 8; k++)
			{   rem[k] = false;
			}
			
			retv = writeOneByte(mfile, rem, 0);
			if (retv < 0) {
				cerr <<"Error "<<retv <<": in writing one byte to marker file for the access table!"<<endl;
				return -23;
			}
		}
		delete[] markerWrite;
	}
	delete[] markerLocation;
	return (retv);	
}








// Write the marker information to the binary file using Algorithm I
int Comp::writeInAlgI(ifstream &old, ofstream &mfile, const int i, const int markerColumn, const int secondLine)
{	int retv = 0;
	//cout << "Write to marker "<<i<<" using algorithm I"<<endl;
	// record which algorithm is used for the marker
	BITS c = {0};
	c.bits1 = 0;
	c.bits2 = 1;
	c.bits3 = 0;
	c.bits4 = 0;
	c.bits5 = 0;
	c.bits6 = 0;
	c.bits7 = 0;
	c.bits8 = 0;
	unsigned char record = *(unsigned char*)(&c);
	mfile.write(reinterpret_cast<const char *>(&record), 1);
	if (mfile.bad()) {
		cerr <<"Error when writing when byte into file!"<<endl;
		return (-49);
	}
	
	// record marker information
	int times = numPerson/4;
	int res = numPerson - times*4;
	
	for(int j = 0; j < times; j++)
	{   bool rem[8];
		for(int k = 0; k < 4; k++)
		{   int countAllele = 0;
			int pcounter = j*4+k;
			
			char allelesT[2];
			if (pcounter == 0)
			{   int pointerPos = secondLine + markerColumn - 1;
				
				
				old.seekg(pointerPos, ios::beg );
			}else {
				int pointerPos = (*lineLength)[pcounter]-3;
				old.seekg( pointerPos, ios::cur);
				
			}
			
			allelesT[0] = old.get();
			old.seekg(1, ios::cur);
			allelesT[1] = old.get();
			
			
			
			if( allelesT[0] == alleleInd[i][0])
			{  countAllele++;
			}
			if( allelesT[1] == alleleInd[i][0])
			{  countAllele++;
			}
			if(allelesT[0] == '0' || allelesT[1] == '0')
			{  countAllele = 3;
			}
			if(countAllele == 0)
			{   rem[k*2] = false;
				rem[k*2+1] = false;
			}else if(countAllele == 1)
			{   rem[k*2] = false;
				rem[k*2+1] = true;
			}else if(countAllele == 2)
			{   rem[k*2] = true;
				rem[k*2+1] = false;
			}else
			{   rem[k*2] = true;
				rem[k*2+1] = true;
			}
		}//end k
		retv = writeOneByte(mfile, rem, 0);
		if (retv < 0) {
			cerr <<"Error "<<retv <<": in writing one byte to marker file using Algorithm I!"<<endl;
			return -61;
		}
	}//end j
	if(res != 0)
	{
		bool rem2[8];
		for(int j = 0; j < res; j++)
		{   int countAllele = 0;
			int pcounter = 4*times + j;
			
			char allelesT[2];
			//cout<<"In file Pos: "<<old.tellg()<<endl;
			if (pcounter == 0)
			{   int pointerPos = secondLine + markerColumn -1;
				old.seekg(pointerPos, ios::beg );
				//cout << "**** file pos: "<<pointerPos<<endl;
			}else {
				int pointerPos = (*lineLength)[pcounter]-3;
				old.seekg( pointerPos, ios::cur);
				//cout << "**** file pos: "<<pointerPos<<endl;
				
			}
			//cout<<"In file Pos: "<<old.tellg()<<endl;
			
			allelesT[0] = old.get();
			old.seekg(1, ios::cur);
			allelesT[1] = old.get();
			//cout << "alleles at 0 read"<<allelesT[0] <<allelesT[1]<<endl;
			if(checkReadBits(old)<0)
			{
				cerr <<"When reading marker information and compressing using Algorithm I ,Error found!"<<endl;
				return -50;
			}
			
			if( allelesT[0] == alleleInd[i][0])
			{  countAllele++;
			}
			if( allelesT[1] == alleleInd[i][0])
			{  countAllele++;
			}
			if( allelesT[0] == '0' || allelesT[1] == '0')
			{  countAllele = 3;
			}
			if(countAllele == 0)
			{   rem2[j*2] = false;
				rem2[j*2+1] = false;
			}else if(countAllele == 1)
			{   rem2[j*2] = false;
				rem2[j*2+1] = true;
			}else if(countAllele == 2)
			{   rem2[j*2] = true;
				rem2[j*2+1] = false;
			}else
			{   rem2[j*2] = true;
				rem2[j*2+1] = true;
			}
			
		}
		for(int j = 3; j > res-1; j--)
		{   rem2[j*2] = true;
			rem2[j*2+1] = true;
		}
		retv = writeOneByte(mfile, rem2, 0);
		if (retv < 0) {
			cerr <<"Error "<<retv <<": in writing one byte to marker file using Algorithm I!"<<endl;
			return -62;
		}
	} 
	
	return retv;
}



// Write the marker information to the binary file using Algorithm I - Speed Priority
int Comp::writeInAlgISpeed(ifstream &old, ofstream &mfile, int i, const char* markerOrig)
{	int retv = 0;
	// record which algorithm is used for the marker
	BITS c = {0};
	c.bits1 = 0;
	c.bits2 = 1;
	c.bits3 = 0;
	c.bits4 = 0;
	c.bits5 = 0;
	c.bits6 = 0;
	c.bits7 = 0;
	c.bits8 = 0;
	unsigned char record = *(unsigned char*)(&c);
	mfile.write(reinterpret_cast<const char *>(&record), 1);
	if (mfile.bad()) {
		cerr <<"Error when writing when byte into file!"<<endl;
		return (-49);
	}


	// record marker information
	int times = numPerson/4;
	int res = numPerson - times*4;
	
	for(int j = 0; j < times; j++)
	{   	bool rem[8];
		for(int k = 0; k < 4; k++)
		{   
			int countAllele = 0;
			int pcounter = j*4+k;
			
			char allelesT[2];
			allelesT[0] = markerOrig[pcounter*2];
			allelesT[1] = markerOrig[pcounter*2+1];
			//cout << "alleles at 0 read"<<allelesT[0] <<allelesT[1]<<endl;
			
			
			if( allelesT[0] == alleleInd[i][0])
			{  countAllele++;
			}
			if( allelesT[1] == alleleInd[i][0])
			{  countAllele++;
			}
			if(allelesT[0] == '0' || allelesT[1] == '0')
			{  countAllele = 3;
			}
			if(countAllele == 0)
			{   rem[k*2] = false;
				rem[k*2+1] = false;
			}else if(countAllele == 1)
			{   rem[k*2] = false;
				rem[k*2+1] = true;
			}else if(countAllele == 2)
			{   rem[k*2] = true;
				rem[k*2+1] = false;
			}else
			{   rem[k*2] = true;
				rem[k*2+1] = true;
			}
		}//end k
		retv = writeOneByte(mfile, rem, 0);
		if (retv < 0) {
			cerr <<"Error "<<retv <<": in writing one byte to marker file using Algorithm I!"<<endl;
			return -61;
		}
	}//end j
	if(res != 0)
	{
		bool rem2[8];
		for(int j = 0; j < res; j++)
		{   int countAllele = 0;
			int pcounter = 4*times + j;
			
			char allelesT[2];
			allelesT[0] = markerOrig[pcounter*2];
			allelesT[1] = markerOrig[pcounter*2+1];
			//cout << "alleles at 0 read"<<allelesT[0] <<allelesT[1]<<endl;
			if(checkReadBits(old)<0)
			{
				cerr <<"When reading marker information and compressing using Algorithm I ,Error found!"<<endl;
				return -1;
			}
			
			if( allelesT[0] == alleleInd[i][0])
			{  countAllele++;
			}
			if( allelesT[1] == alleleInd[i][0])
			{  countAllele++;
			}
			if( allelesT[0] == '0' || allelesT[1] == '0')
			{  countAllele = 3;
			}
			if(countAllele == 0)
			{   rem2[j*2] = false;
				rem2[j*2+1] = false;
			}else if(countAllele == 1)
			{   rem2[j*2] = false;
				rem2[j*2+1] = true;
			}else if(countAllele == 2)
			{   rem2[j*2] = true;
				rem2[j*2+1] = false;
			}else
			{   rem2[j*2] = true;
				rem2[j*2+1] = true;
			}
			
		}
		for(int j = 3; j > res-1; j--)
		{   rem2[j*2] = true;
			rem2[j*2+1] = true;
		}
		retv = writeOneByte(mfile, rem2, 0);
		if (retv < 0) {
			cerr <<"Error "<<retv <<": in writing one byte to marker file using Algorithm I!"<<endl;
			return -62;
		}
	} 
	return retv;

}

// Write the marker information to the binary file using Algorithm II
int Comp::writeInAlgII(ifstream &old, ofstream &mfile, int i, const int markerColumn, const int secondLine)
{//	cout << "Write to marker "<<i<<" using algorithm II"<<endl;
	int retv = 0;
	// record which algorithm is used for the marker
	BITS c={0};
	c.bits1 = 1;
	c.bits2 = 0;
	c.bits3 = 0;
	c.bits4 = 0;
	c.bits5 = 0;
	c.bits6 = 0;
	c.bits7 = 0;
	c.bits8 = 0;
	unsigned char record=*(unsigned char*)(&c);
	mfile.write(reinterpret_cast<const char *>(&record), 1);
	if (mfile.bad()) {
		cerr <<"Error when writing when byte into file!"<<endl;
		return (-48);
	}
	
	// ------------------------algorithm II --------------------------------------------------------------------------//
	//  The minal allele heterozygous and homozygous genotypes are indicated by subject locations
	vector<bool*> *heteT = new vector<bool*>;
	vector<bool*> *homoT = new vector<bool*>;
	vector<bool*> *missingT = new vector<bool*>;
	
	for(int j = 0; j<numPerson; j++)
	{	
		
		char allelesT[2];
		if (j == 0)
		{   int pointerPos = secondLine + markerColumn-1;
			old.seekg(pointerPos, ios::beg );
		}else {
			int pointerPos = (*lineLength)[j]-3;
			old.seekg(pointerPos, ios::cur);
			
		}
		
		allelesT[0] = old.get();
		old.seekg(1, ios::cur);
		allelesT[1] = old.get();
		if(j==0){
		//cout <<"allele 1 :"<<allelesT[0] <<"allele 2: "<<allelesT[1]<<endl;
		}
		if(checkReadBits(old)<0)
		{
			cerr <<"When reading marker information and compressing using Algorithm II ,Error found!"<<endl;
			return -51;
		}
		
	//	cout <<"minor allele "<<alleleInd[i][0]<<endl;	
		int countAllele=0;
		if( allelesT[0] == alleleInd[i][0])
		{  countAllele++;
		}
		if( allelesT[1] == alleleInd[i][0])
		{  countAllele++;
		}
		if( allelesT[0] == '0' || allelesT[1] == '0')
		{  countAllele=3;
		}
	  //      cout <<"count : "<<countAllele<<endl;
	
		if(countAllele == 0)
		{  // do nothing for homozygous major allele
		}else if(countAllele == 1)
		{  
			bool* location = getLocation(j, bitPer);
			if (location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				retv = -31;
				return (retv);
			}
			heteT->push_back(location);
			
		}else if(countAllele==2)
		{  
			bool* location = getLocation(j, bitPer);
			if (location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				retv = -32;
				return (retv);
			}
			homoT->push_back(location);
			
		}else if (countAllele == 3) {
			bool* location = getLocation(j, bitPer);
			if ( location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				retv = -33;
				return (retv);
			}
			missingT->push_back(location);
		}else
		{   cerr << "!! Wrong count of alleles !!"<<endl;
			retv = (-34);
			return retv;
		}
		
	}
	
	int nHete = (int) heteT -> size();
	bool* nHeteB = getLocation(nHete, bitPer);
	if ( nHeteB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-35);
	}
	
	int nHomo = (int) homoT->size();
	bool* nHomoB = getLocation(nHomo, bitPer);
	if ( nHomoB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-36);
	}
	
	int nMissing = (int) missingT-> size();
	bool* nMissingB = getLocation(nMissing, bitPer);
	if ( nMissingB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-37);
	}
	
	int nAllBits  = bitPer*(1+nHete+nHomo+1+nMissing+1);
	int nAllBytes = (int)((nAllBits)/8.0);
	int nAllRes   = (nAllBits) - 8 * nAllBytes;
	
	bool allBits[nAllBits];
	
	// check
	if(nHomo != numHomoAt0[i])
	{  cerr << "**************** Different number of Homogeneous genotype: old "<<
		numHomoAt0[i] <<" ; new "<<nHomo<<endl;
	   cerr <<"old numHete: "<<numHeter[i] <<" ;new "<<nHete<<"old numMissing: "<<numMissing[i] <<"; new: "<<nMissing<<endl;
		retv = -38;
		return retv;
	}
	if(nHete != numHeter[i])
	{  cerr << "**************** Different number of Heterogeneous genotype: old "<<
		numHeter[i] <<" ; new "<<nHete<<endl;
	   cerr <<"old numHomo: "<<numHomoAt0[i] <<" ;new "<<nHomo<<"old numMissing: "<<numMissing[i] <<"; new: "<<nMissing<<endl;
		retv = -39;
		return retv;
	}
	if(nMissing != numMissing[i])
	{  cerr << "**************** Different number of missing genotype: old "<<
		numMissing[i] <<" ; new "<<nMissing<<endl;
	   cerr <<"old numHomo: "<<numHomoAt0[i] <<" ;new "<<nHomo<<"old numHete: "<<numHeter[i] <<"; new: "<<nHete<<endl;
		retv = -40;
		return retv;
	}
	
	
	for (int j = 0; j<bitPer; j++) 
	{
		allBits[j] = nHeteB[j];
	}
	
	for (int j = 0; j<bitPer; j++) 
	{
		allBits[bitPer+j] = nHomoB[j];
	}
	
	for (int j = 0; j < bitPer; j++) 
	{
		allBits[bitPer*2+j] = nMissingB[j];
	}
	
	for (int j = 0; j<nHete; j++) 
	{
		for (int m = 0; m < bitPer; m++) 
		{
			allBits[bitPer*3+j*bitPer+m] = (heteT -> at(j))[m];
		}
		
	}
	
	
	for(int j = 0; j<nHomo; j++)
	{	
		for(int m = 0; m < bitPer; m++)
		{  allBits[(bitPer*(nHete+3)+j*bitPer+m)] = (homoT->at(j))[m];
		}
	}
	
	
	for(int j = 0; j < nMissing; j++)
	{	for( int m = 0; m < bitPer; m++)
	{	allBits[bitPer*(1+nHete+1+nHomo+1)+j*bitPer+m] = (missingT->at(j))[m];
	}
	}
	
	
	// ************************* For all genotypes
	for(int k = 0; k < (nAllBytes); k++)
	{	int pos = k*8;
		retv = writeOneByte(mfile, allBits, pos);
		if (retv < 0) {
			cerr <<"Error in writing one byte to marker file using Algorithm II!"<<endl;
			return retv;
		}
	}
	
	if (nAllRes != 0) {
		bool rem[8];
		int pos = nAllBytes*8;
		for(int k = 0; k < nAllRes; k++)
		{	
			rem[k] = allBits[pos+k];
		}
		for (int k = nAllRes; k < 8; k++)
		{   rem[k] = false;
		}
		
		retv = writeOneByte(mfile, rem, 0);
		if (retv < 0) {
			cerr <<"Error in writing one byte to marker file using Algorithm II!"<<endl;
			return retv;
		}
	}
	
	//clean 
	for (int it = 0; it < (int)heteT->size(); it++) 
	{
		delete[] (*heteT)[it];
		
	}
	for (int it = 0; it < (int)homoT->size(); it++) 
	{
		delete[] (*homoT)[it];
		
	}
	for (int it = 0; it < (int)missingT->size(); it++) 
	{
		delete[] (*missingT)[it];
		
	}
	delete[] nHomoB;
	delete[] nHeteB;
	delete[] nMissingB;
	delete heteT;
	delete homoT;
	delete missingT;
	return retv;
}

// Write the marker information to the binary file using Algorithm II - Speed Priority
int Comp::writeInAlgIISpeed(ifstream &old, ofstream &mfile, int i, char* markerOrig)
{	int retv = 0;
	// record which algorithm is used for the marker
	BITS c={0};
	c.bits1 = 1;
	c.bits2 = 0;
	c.bits3 = 0;
	c.bits4 = 0;
	c.bits5 = 0;
	c.bits6 = 0;
	c.bits7 = 0;
	c.bits8 = 0;
	unsigned char record=*(unsigned char*)(&c);
	mfile.write(reinterpret_cast<const char *>(&record), 1);
	if (mfile.bad()) {
		cerr <<"Error when writing when byte into file!"<<endl;
		return (-48);
	}
	
	// ------------------------algorithm II --------------------------------------------------------------------------//
	//  The minal allele heterozygous and homozygous genotypes are indicated by subject locations	
	vector<bool*> *heteT = new vector<bool*>;
	vector<bool*> *homoT = new vector<bool*>;
	vector<bool*> *missingT = new vector<bool*>;
	
	for(int j = 0; j<numPerson; j++)
	{	
		char allelesT[2];
		allelesT[0] = markerOrig[j*2];
		allelesT[1] = markerOrig[j*2+1];
		
		int countAllele=0;
		if( allelesT[0] == alleleInd[i][0])
		{  countAllele++;
		}
		if( allelesT[1] == alleleInd[i][0])
		{  countAllele++;
		}
		if( allelesT[0] == '0' || allelesT[1] == '0')
		{  countAllele=3;
		}
		
		if(countAllele == 0)
		{  // do nothing for homozygous major allele
		}else if(countAllele == 1)
		{  
			bool* location = getLocation(j, bitPer);
			if (location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				retv = -31;
				return (retv);
			}
			heteT->push_back(location);
			
		}else if(countAllele==2)
		{  
			bool* location = getLocation(j, bitPer);
			if (location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				retv = -32;
				return (retv);
			}
			homoT->push_back(location);
			
		}else if (countAllele == 3) {
			bool* location = getLocation(j, bitPer);
			if ( location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				retv = -33;
				return (retv);
			}
			missingT->push_back(location);
		}else
		{   cerr << "!! Wrong count of alleles !!"<<endl;
			retv = (-34);
			return retv;
		}
		
	}
	int nHete = (int) heteT -> size();
	bool* nHeteB = getLocation(nHete, bitPer);
	if ( nHeteB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-35);
	}
	
	int nHomo = (int) homoT->size();
	bool* nHomoB = getLocation(nHomo, bitPer);
	if ( nHomoB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-36);
	}
	
	int nMissing = (int) missingT-> size();
	bool* nMissingB = getLocation(nMissing, bitPer);
	if ( nMissingB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-37);
	}
	
	int nAllBits  = bitPer*(1+nHete+nHomo+1+nMissing+1);
	int nAllBytes = (int)((nAllBits)/8.0);
	int nAllRes   = (nAllBits) - 8 * nAllBytes;
	
	bool allBits[nAllBits];
	
	// check
	if(nHomo != numHomoAt0[i])
	{  cerr << "**************** Different number of Homogeneous genotype: old "<<
		numHomoAt0[i] <<" ; new "<<nHomo<<endl;
		retv = -38;
		return retv;
	}
	if(nHete != numHeter[i])
	{  cerr << "**************** Different number of Heterogeneous genotype: old "<<
		numHeter[i] <<" ; new "<<nHete<<endl;
		retv = -39;
		return retv;
	}
	if(nMissing != numMissing[i])
	{  cerr << "**************** Different number of missing genotype: old "<<
		numMissing[i] <<" ; new "<<nMissing<<endl;
		retv = -40;
		return retv;
	}
	
	
	for (int j = 0; j<bitPer; j++) 
	{
		allBits[j] = nHeteB[j];
	}
	
	for (int j = 0; j<bitPer; j++) 
	{
		allBits[bitPer+j] = nHomoB[j];
	}
	
	for (int j = 0; j < bitPer; j++) 
	{
		allBits[bitPer*2+j] = nMissingB[j];
	}
	
	for (int j = 0; j<nHete; j++) 
	{
		for (int m = 0; m < bitPer; m++) 
		{
			allBits[bitPer*3+j*bitPer+m] = (heteT -> at(j))[m];
		}
		
	}

	for(int j = 0; j<nHomo; j++)
	{	
		for(int m = 0; m < bitPer; m++)
		{  allBits[(bitPer*(nHete+3)+j*bitPer+m)] = (homoT->at(j))[m];
		}
	}
	
	
	for(int j = 0; j < nMissing; j++)
	{	for( int m = 0; m < bitPer; m++)
	{	allBits[bitPer*(1+nHete+1+nHomo+1)+j*bitPer+m] = (missingT->at(j))[m];
	}
	}
	
	//cout<<"Write to Marker: "<<i<<endl;
	
	// ************************* For all genotypes
	for(int k = 0; k < (nAllBytes); k++)
	{	int pos = k*8;
		retv = writeOneByte(mfile, allBits, pos);
		if (retv < 0) {
			cerr <<"Error in writing one byte to marker file using Algorithm II!"<<endl;
			return retv;
		}
	}
	
	if (nAllRes != 0) {
		bool rem[8];
		int pos = nAllBytes*8;
		for(int k = 0; k < nAllRes; k++)
		{	
			rem[k] = allBits[pos+k];
		}
		for (int k = nAllRes; k < 8; k++)
		{   rem[k] = false;
		}
		
		retv = writeOneByte(mfile, rem, 0);
		if (retv < 0) {
			cerr <<"Error in writing one byte to marker file using Algorithm II!"<<endl;
			return retv;
		}
	}

	//clean
	for (int it = 0; it < (int)heteT->size(); it++) 
	{
		delete[] (*heteT)[it];
		
	}
	for (int it = 0; it < (int)homoT->size(); it++) 
	{
		delete[] (*homoT)[it];
		
	}
	for (int it = 0; it < (int)missingT->size(); it++) 
	{
		delete[] (*missingT)[it];
		
	}
	delete[] nHomoB;
	delete[] nHeteB;
	delete[] nMissingB;
	delete heteT;
	delete homoT;
	delete missingT;
	return retv;
}



// Write the marker information to the binary file using Algorithm III
int Comp::writeInAlgIII(ifstream &old, ofstream &mfile, const int i, const int markerColumn, const int secondLine)
{
	int retv = 0;
	// record which algorithm is used for the marker
	BITS c = {0};
	c.bits1 = 1;
	c.bits2 = 1;
	c.bits3 = 0;
	c.bits4 = 0;
	c.bits5 = 0;
	c.bits6 = 0;
	c.bits7 = 0;
	c.bits8 = 0;
	unsigned char record = *(unsigned char*)(&c);
	mfile.write(reinterpret_cast<const char *>(&record), 1);
	if (mfile.bad()) {
		cerr <<"Error when writing when byte into file!"<<endl;
		return (-47);
	}
	
	// record the marker information
	// ------------------------algorithm III --------------------------------------------------------------------------//
	//  The minal allele heterozygous genotype are indicated by binary digits for each subject, eg 10001, first and fifth have heterzygous genotype
	//  The homozygous genotype are indicated by subject id number
	bool* hete = new bool[numPerson];
	vector<bool*> *homoT = new vector<bool*>;
	vector<bool*> *missingT = new vector<bool*>;
	
	for(int j = 0; j<numPerson; j++)
	{   hete[j] = false;
		char allelesT[2];
		if (j == 0)
		{   int pointerPos = secondLine + markerColumn-1;
			old.seekg(pointerPos, ios::beg );
		}else {
			int pointerPos = (*lineLength)[j]-3;
			old.seekg(pointerPos, ios::cur);
			//cout << "**File pos: "<<pointerPos<<endl;
			
		}
		
		allelesT[0] = old.get();
		old.seekg(1, ios::cur);
		allelesT[1] = old.get();
		if(checkReadBits(old)<0)
		{
			cerr <<"When reading marker information and compressing using Algorithm III ,Error found!"<<endl;
			return -1;
		}
		
		int countAllele=0;
		if( allelesT[0] == alleleInd[i][0])
		{  countAllele++;
		}
		if( allelesT[1] == alleleInd[i][0])
		{  countAllele++;
		}
		if( allelesT[0] == '0' || allelesT[1] == '0')
		{  countAllele = 3;
		}
		
		if(countAllele == 0)
		{  // do nothing for homozygous major allele
		}else if(countAllele == 1)
		{   hete[j] = true;
			
		}else if(countAllele == 2)
		{   bool* location = getLocation(j, bitPer);
			if ( location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				return (-41);
			}
			homoT->push_back(location);
		}else
		{   bool* location = getLocation(j, bitPer);
			if ( location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				return (-42);
			}
			missingT->push_back(location);
		}
	}
	
	
	int nHomo = (int) homoT->size();
	bool* nHomoB = getLocation(nHomo, bitPer);
	if (nHomoB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-43);
	}
	int nMissing = (int) missingT-> size();
	bool* nMissingB = getLocation(nMissing, bitPer);
	if ( nMissingB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-44);
	}
	
	int nAllBits  = numPerson+bitPer*(nHomo+1+nMissing+1);
	int nAllBytes = (int)((nAllBits)/8.0);
	int nAllRes   = (nAllBits) - 8 * nAllBytes;
	
	bool allBits[nAllBits];
	
	// check
	if(nHomo != numHomoAt0[i])
	{  
		cerr << "**************** Different number of Homogeneous genotype: old "<<
		numHomoAt0[i] <<" ; new "<<nHomo<<endl;
		retv = -45;
	}
	if(nMissing != numMissing[i])
	{  
		cerr << "**************** Different number of missing genotype: old "<<
		numMissing[i] <<" ; new "<<nMissing<<endl;
		retv = -46;
	}
	
	for (int j = 0; j<numPerson; j++)
	{
		allBits[j] = hete[j];
	}
	
	for (int j = 0; j<bitPer; j++) 
	{
		allBits[numPerson+j] = nHomoB[j];
	}
	
	for (int j = 0; j < bitPer; j++) 
	{
		allBits[numPerson+bitPer+j] = nMissingB[j];
	}
	
	for(int j = 0; j<nHomo; j++)
	{	
		for(int m = 0; m < bitPer; m++)
		{  allBits[(numPerson+bitPer*2+j*bitPer+m)] = (homoT->at(j))[m];
		}
	}
	
	
	for(int j = 0; j < nMissing; j++)
	{	for( int m = 0; m < bitPer; m++)
		{	 allBits[numPerson+bitPer*(1+nHomo+1)+j*bitPer+m] = (missingT->at(j))[m];
		}
	}
	
	
	
	// ************************* For all genotypes
	for(int k = 0; k < (nAllBytes); k++)
	{	int pos = k*8;
		retv = writeOneByte(mfile, allBits, pos);
		if (retv < 0) {
			cerr <<"Error in writing one byte to marker file using Algorithm III!"<<endl;
			return retv;
		}
	}
	
	
	if (nAllRes!=0) 
	{
		bool rem[8];
		int pos = nAllBytes*8;
		for(int k = 0; k < nAllRes; k++)
		{	
			rem[k] = allBits[pos+k];
		}
		for (int k= nAllRes; k < 8; k++)
		{   rem[k] = false;
		}
		
		
		retv = writeOneByte(mfile, rem, 0);
		if (retv < 0) {
			cerr <<"Error in writing one byte to marker file using Algorithm III!"<<endl;
			return retv;
		}
	}
	
    // clean
	for (int it = 0; it < (int)homoT->size(); it++) 
	{
		delete[] (*homoT)[it];
		
	}
	for (int it = 0; it < (int)missingT->size(); it++) 
	{
		delete[] (*missingT)[it];
		
	}
	delete[] nHomoB;
	delete[] nMissingB;
	delete[] hete;
	delete homoT;
	delete missingT;
	return retv;
}

// Write the marker information to the binary file using Algorithm III - Speed Priority
int Comp::writeInAlgIIISpeed(ifstream &old, ofstream &mfile, const int i, char* markerOrig)
{	int retv = 0;
	
	// record which algorithm is used for the marker
	BITS c = {0};
	c.bits1 = 1;
	c.bits2 = 1;
	c.bits3 = 0;
	c.bits4 = 0;
	c.bits5 = 0;
	c.bits6 = 0;
	c.bits7 = 0;
	c.bits8 = 0;
	unsigned char record = *(unsigned char*)(&c);
	mfile.write(reinterpret_cast<const char *>(&record), 1);
	if (mfile.bad()) {
		cerr <<"Error when writing when byte into file!"<<endl;
		return (-47);
	}
	
	// record the marker information
	// ------------------------algorithm III --------------------------------------------------------------------------//
	//  The minal allele heterozygous genotype are indicated by binary digits for each subject, eg 10001, first and fifth have heterzygous genotype
	//  The homozygous genotype are indicated by subject id number
	bool* hete = new bool[numPerson];
	vector<bool*> *homoT = new vector<bool*>;
	vector<bool*> *missingT = new vector<bool*>;
	
	for(int j = 0; j<numPerson; j++)
	{       hete[j] = false;
		char allelesT[2];
		allelesT[0] = markerOrig[j*2];
		allelesT[1] = markerOrig[j*2+1];
		
		int countAllele=0;
		if( allelesT[0] == alleleInd[i][0])
		{  countAllele++;
		}
		if( allelesT[1] == alleleInd[i][0])
		{  countAllele++;
		}
		if( allelesT[0] == '0' || allelesT[1] == '0')
		{  countAllele = 3;
		}
		
		if(countAllele == 0)
		{  // do nothing for homozygous major allele
		}else if(countAllele == 1)
		{   hete[j] = true;
			
		}else if(countAllele == 2)
		{   bool* location = getLocation(j, bitPer);
			if ( location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				return (-41);
			}
			homoT->push_back(location);
		}else
		{   bool* location = getLocation(j, bitPer);
			if ( location == NULL)
			{  
				cerr << "Null pointer returned by getLocation function!"<<endl;
				return (-42);
			}
			missingT->push_back(location);
		}
	}
	

	int nHomo = (int) homoT->size();
	bool* nHomoB = getLocation(nHomo, bitPer);
	if (nHomoB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-43);
	}
	int nMissing = (int) missingT-> size();
	bool* nMissingB = getLocation(nMissing, bitPer);
	if ( nMissingB == NULL)
	{  
		cerr << "Null pointer returned by getLocation function!"<<endl;
		return (-44);
	}
	
	int nAllBits  = numPerson+bitPer*(nHomo+1+nMissing+1);
	int nAllBytes = (int)((nAllBits)/8.0);
	int nAllRes   = (nAllBits) - 8 * nAllBytes;
	
	bool allBits[nAllBits];

	//check
	if(nHomo != numHomoAt0[i])
	{  
		cerr << "**************** Different number of Homogeneous genotype: old "<<
		numHomoAt0[i] <<" ; new "<<nHomo<<endl;
		retv = -45;
	}
	if(nMissing != numMissing[i])
	{  
		cerr << "**************** Different number of missing genotype: old "<<
		numMissing[i] <<" ; new "<<nMissing<<endl;
		retv = -46;
	}
	
	for (int j = 0; j<numPerson; j++)
	{
		allBits[j] = hete[j];
	}
	
	for (int j = 0; j<bitPer; j++) 
	{
		allBits[numPerson+j] = nHomoB[j];
	}
	
	for (int j = 0; j < bitPer; j++) 
	{
		allBits[numPerson+bitPer+j] = nMissingB[j];
	}
	
	for(int j = 0; j<nHomo; j++)
	{	
		for(int m = 0; m < bitPer; m++)
		{  allBits[(numPerson+bitPer*2+j*bitPer+m)] = (homoT->at(j))[m];
		}
	}
	
	
	for(int j = 0; j < nMissing; j++)
	{	for( int m = 0; m < bitPer; m++)
	{	 allBits[numPerson+bitPer*(1+nHomo+1)+j*bitPer+m] = (missingT->at(j))[m];
	}
	}
	
	//cout<<"Write to Marker: "<<i<<endl;
	
	
	// ************************* For all genotypes
	for(int k = 0; k < (nAllBytes); k++)
	{	int pos = k*8;
		retv = writeOneByte(mfile, allBits, pos);
		if (retv < 0) {
			cerr <<"Error in writing one byte to marker file using Algorithm III!"<<endl;
			return retv;
		}
	}
	
	
	if (nAllRes!=0) 
	{
		bool rem[8];
		int pos = nAllBytes*8;
		for(int k = 0; k < nAllRes; k++)
		{	
			rem[k] = allBits[pos+k];
		}
		for (int k= nAllRes; k < 8; k++)
		{   rem[k] = false;
		}
		
		
		retv = writeOneByte(mfile, rem, 0);
		if (retv < 0) {
			cerr <<"Error in writing one byte to marker file using Algorithm III!"<<endl;
			return retv;
		}
	}

	//clean
	for (int it = 0; it < (int)homoT->size(); it++) 
	{
		delete[] (*homoT)[it];
		
	}
	for (int it = 0; it < (int)missingT->size(); it++) 
	{
		delete[] (*missingT)[it];
		
	}
	delete[] nHomoB;
	delete[] nMissingB;
	delete[] hete;
	delete homoT;
	delete missingT;
	return retv;

}



//Write one bype to the binary file
int Comp::writeOneByte(ofstream& mfile, const bool* const rem, const int start)
{
	BITS c  = {0};
	c.bits1 = rem[start];
	c.bits2 = rem[start+1];
	c.bits3 = rem[start+2];
	c.bits4 = rem[start+3];
	c.bits5 = rem[start+4];
	c.bits6 = rem[start+5];
	c.bits7 = rem[start+6];
	c.bits8 = rem[start+7];
	char record=*(char*)(&c);
	mfile.write((&record), 1);
	if (mfile.bad()) {
		cerr <<"Error when writing when byte into file!"<<endl;
		return (-62);
	}
	return 0;
}

int Comp::checkReadBits(const ifstream& in)
{	int ans = 0;
	if (in.eof() )
	{
		cerr <<"The end of the file is reached!"<<endl;
		ans = -63;
	}
	if (in.bad())
	{
		cerr <<"Error when reading the binary file!"<<endl;
		ans = -64;
	}
	return ans;
}

}

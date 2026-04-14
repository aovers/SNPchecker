## Object : SNPflagger, check if a sample is related to any previous samples
## Date : November 2023
## Author : Alexis Overs
## Contact : aovers@chu-besancon.fr
## Bugs : none

## TO DO
# Make read vcf files
# make config file a json
# exclude chr, comma separated

# Always implement to db, just check the number of SNP at the comparaison

import os
import re
import sys
import argparse
import shutil
from datetime import datetime
import math

def read_config_file(config_file) -> dict:
    """
        Read the config file and return the configuration options as a dictionnary.
        The config file is tab separated.
    """
    config_out = {}
    with open(config_file, 'r') as f:
        for i in f:
            i = i.strip()

            # empty linesand  lines starting with '#' are ignored
            if len(i) == 0 or i[0] == '#':
                continue
            
            if '=' not in i:
                raise ValueError('option and value are not delimited at line :\n' +
                i +
                '\na \\n is expected')

            i = i.strip().split('=')

            if len(i)> 2:
                raise ValueError('config file has more than one value for an option :\n' + i)
            if len(i)< 2:
                raise ValueError('config file has an option without value or a value without option :\n' + i)

            config_out[i[0].strip()] = i[1].strip()
    return(config_out)

def check_config_file_is_valid(config) -> dict:
    """
        Parse the config file and set parameters
        If any parameter is not valid, the script is stoped
        and the configuration file error is displayed to the standar output
    """
    
    # error encouted in the config file suposed to stay at length zero
    configError = ""

    # Check the path
    for i in ['dbDir', 'runDir', 'tmpDir', 'repportDir']:
        try :
            if not os.path.exists(config[i]):
                configError = configError + i + ' does not exist\n'
        except KeyError:
            configError = configError + i + ' is not in config file\n'


    # Check the integers 
    for i in ['minDepth','minHetero','maxHetero','minHomozy','minNbOfSNP']:
        
        try:
            config[i] = int(config[i])
        except ValueError:
            configError = configError + i + 'is not an integer\n'
        except KeyError:
            configError = configError + i + ' is not in config file\n'
    

    # Check the floats
    for i in ['corrThreshold','minGnomad']:
        try:
            config[i] = float(config[i])

            if not config[i] >= 0 and config[i] <= 1:
                configError = configError + i + 'must be between 0 and 1\n'
        except ValueError:
            configError = configError + i + ' is not a float\n'
        except KeyError:
                configError = configError + i + ' is not in config file\n'

    # Check the strings
    try:
        if config['runOrAlldb'] not in ['Alldb', 'runOnly', 'runToDb']:
            configError = configError + config['runOrAlldb'] + 'is not one of : Alldb / runOnly / runToDb'
    except KeyError:
        configError = configError + i + ' is not in config file\n'
    
    # Check the boolean
    if config['checkFileName'] not in ['0','1']:
            configError = configError + config['checkFileName'] + 'is not 1 or 0'

    # if any error are caught, stop the script and display the errors 
    if len(configError) > 0:
        print(configError)
        sys.exit(1)
    else:
        return(config)


def check_file_name_is_OK(filename, fileNamePattern, checkfile) -> bool:
    
    if re.match(fileNamePattern, filename) != None and checkfile:
        return(True)
    else:
        print(filename + ' is not Inlog sample', file=sys.stderr)
        return(False)

def check_header_is_OK(header, selectColumns) -> bool:
    """
        Return a boolean indicating if all the required headers are in the input file.
    """
    
    if all([header.strip().split('\t').index(x) for x in selectColumns]):
        return(True)
    else:
        return(False)   


def read_vcf():
    """
        Read a vcf file and return a list of variant
    """

def read_txt():
    """
        Read a txt file and return a list of variant
    """

def implement_db(config) -> list:
    
    """
        Add the sample to the database for retrospective comparison
        Implement the run directory
    """

    if len(os.listdir(config['runDir'])) == 0:
        print('Run directory ' + config['runDir'] + ' is empty')
        sys.exit(1)

    file_pass_filter = []

    dbfiles = os.listdir(config['dbDir'])

    for i in os.listdir(config['runDir']):
        

        # Check that sample name is an inlog number (exclude controls)
        j = i.split('-')[0]
        if config['checkFileName']:
            if not check_file_name_is_OK(filename = j,
                                         fileNamePattern = config['fileNamePattern'],
                                         checkfile=config['checkFileName']):
                continue

        filename = j + '.txt'
        
        # load file into ram
        fin = open(config['runDir'] + '/' + i, 'r')
        
        header = fin.readline()
            
        if not check_header_is_OK(header = header, selectColumns = config['selectColumns']):
            print(filename + ' doesn\'t have the required header',  file = sys.stderr)
            continue
        else:
            selectColumnsIndex = [header.split('\t').index(x) for x in config['selectColumns']]
            file_pass_filter.append(j)
        
        # get the rest of the file 
        tmp = fin.read().split('\n')
        fin.close()


        # skip file if already in database
        if filename not in dbfiles:
            
            # write into database variant file
            fout = open(config['dbDir'] + '/' + filename, 'w')
            
            # sp = SNP points
            sp = []
            variants = []

            for variant in tmp:
                variant = variant.split('\t')

                # exclude empty line
                if len(variant) == 1 :
                    continue
                
                # only use selected columns
                variant = [variant[x] for x in selectColumnsIndex]
                
                var = {}
                # Selected column are fixed in script
                # chr, pos, ref, alt, depth, af, gnomad
                for key, value in zip(['chr', 'pos', 'ref', 'alt', 'depth', 'af', 'gnomad'], variant):
                    var[key] = value

                # exclude depth <300
                if int(var['depth']) < int(config['minDepth']):
                    continue
                
                # exclude InDel
                if len(var['ref']) > 1 or len(var['alt']) > 1:
                    continue

                # exclude gnomad unknown
                if var['gnomad'] == '' or var['gnomad'] == '.' :
                    continue

                # exclude gnomad under configfile threshold, otherwise implement it
                if float(var['gnomad']) < float(config['minGnomad']):
                    continue
                    
                # exclude allelic unlikely constit
                var['af'] = float(var['af'].strip().replace('%',''))
                
                if not (int(config['minHetero']) <= var['af'] <= int(config['maxHetero']) or var['af'] >= int(config['minHomozy'])):
                    continue
                
                # write heterozygous as 1/0 and homozygous as 1/1
                else:
                    if var['af'] >= int(config['minHomozy']):
                        var['af'] = '1/1'
                    else:
                        var['af'] = '1/0'
                
                variants.append(var['chr'] + '\t' + var['pos'] + '\t' + var['pos'] + '\t' # mandatory columns
                                + var['ref'] + '>' + var['alt'] + '\t' + var['af'])
                sp.append(float(var['gnomad']))

            # snpScore = 1
            # for i in sp:
            #     snpScore = snpScore * i
            # 
            # fout.write('snpScore=' + str(round(-math.log10(snpScore),1)) + '\n')
            fout.write('\n'.join(variants))

            fout.close()
            

            # # If not enough variant, the file is deleted
            # if nbVariant < config['minNbOfSNP']:
            #     os.remove(config['dbDir'] + '/' + filename)
        
        # copy file in the tmp directory 
        shutil.copy(os.path.join(config['dbDir'], filename), 
                    os.path.join(config['tmpDir'], filename))
        

    return(file_pass_filter)

def compare_samples(file1, file1content, file2, config) -> str:
    """
        If 2 samples cannot be compared due to not enough SNP, their relation is set to 0
        file1 = path of a file to compare
        file1content = content of a file1
        file2 = path of a file to compare
        config = dictionnary from the config file and arguments
    """
    # fin1 = open(file1, 'r')
    # tmp1 = set(fin1.read().split('\n'))
    # fin1.close()

    fin2 = open(file2, 'r')
    file2content = set(fin2.read().split('\n'))
    fin2.close()

    # If a corr is not possible due to insufficient SNP, return a negative
    if min(len(file1content),len(file2content)) <= config['minNbOfSNP']:
        return(os.path.basename(file1).replace('.txt', '') +
           '\t' + 
           os.path.basename(file2).replace('.txt', '') + 
           '\t' + 
           '-1' + 
           '\n')

    return(os.path.basename(file1).replace('.txt', '') +
           '\t' + 
           os.path.basename(file2).replace('.txt', '') + 
           '\t' + 
           str(round(len(file1content.intersection(file2content)) / min(len(file1content), len(file2content)),2)) + 
           '\n')

def clear_tmp_folder(tmpFolder) -> None:
    for files in os.listdir(tmpFolder):
        os.remove(os.path.join(tmpFolder, files))    

def main() -> None:

    # Parse the arguments
    parser = argparse.ArgumentParser(
        prog='SNPflagger.py',
        description='Check if samples are related based on their SNP',
        epilog='A config file is required, arguments can be passed for testing'
    )

    parser.add_argument('-c','--config_file', default='./config.txt')
    
    args = parser.parse_args()

    # Read the config file 
    if os.path.isfile(args.config_file):
        
        config = read_config_file(config_file=args.config_file)
        
        config = check_config_file_is_valid(config = config)
    else:
        print(args.config_file + ' not found', file = sys.stderr)
        sys.exit(1)
    
    
    # Inlog pattern is a regex and selectColumns is a list
    config['checkFileName'] = True if config['checkFileName'] == '1' else False
    if config['checkFileName']:
        config['fileNamePattern'] = re.compile(config['fileNamePattern'])
    
    config['selectColumns'] = config['selectColumns'].split(',') 
    
    # Clear tmp folder before process
    clear_tmp_folder(tmpFolder=config['tmpDir'])
    
    # Read the files and implement the Db
    valid_files = implement_db(config=config)
    
    if config['runOrAlldb'] == 'Alldb':
        SampleToCheck = config['dbDir']
    else:
        SampleToCheck = config['tmpDir']

    SampleToCheck = [SampleToCheck + '/' + x for x in os.listdir(SampleToCheck)]

    # Initialize the outputfile for raw corr ratio
    foutRawName = os.path.join(config['repportDir'],
                config['runOrAlldb'] + 
                '-RawCorrRatio-' +
                datetime.now().strftime("%Y-%m-%d") +
                '.txt')
    
    foutRaw = open(foutRawName, 'w')

    # Write the header
    foutRaw.write('file1\tfile2\tcorr\n')
    
    # Make the comparison
    if config['runOrAlldb'] == 'Alldb':
        # Compare database samples to database
        for i in SampleToCheck:
            tmp = open(i, 'r')
            j = set(tmp.read().split('\n'))
            tmp.close()
            [foutRaw.write(compare_samples(file1 = i, file1content=j, file2 = x, config=config)) for x in SampleToCheck[SampleToCheck.index(i):] if i != x]
    else:
        # Compare run samples only in run
        for i in SampleToCheck:
            tmp = open(i, 'r')
            j = set(tmp.read().split('\n'))
            tmp.close()
            [foutRaw.write(compare_samples(file1 = i, file1content=j, file2 = x, config=config)) for x in SampleToCheck[SampleToCheck.index(i):] if i != x]
    
        # Compare run samples to database
        if config['runOrAlldb'] == 'runToDb':
            # Set list of db file and remove the files from the run
            samplesInDb = os.listdir(config['dbDir'])
            samplesInDb = [config['dbDir'] + '/' + x for x in samplesInDb if x not in os.listdir(config['tmpDir'])]

            for i in SampleToCheck:
                tmp = open(i, 'r')
                j = set(tmp.read().split('\n'))
                tmp.close()
                [foutRaw.write(compare_samples(file1 = i, file1content=j, file2 = x, config=config)) for x in samplesInDb if i != x]

    foutRaw.close()
    
    # Clear tmp folder after process
    clear_tmp_folder(tmpFolder=config['tmpDir'])

    # Open the raw outputfile
    fRaw = open(foutRawName,'r')
    raw = [x.strip().split('\t') for x in fRaw.readlines()]
    fRaw.close()

    file1 = []
    file2 = []
    corr = []

    # for i in raw[1:]:
    for i in raw[1:]:
        file1.append(i[0])
        file2.append(i[1])
        corr.append(i[2])

    # Declare samples dictionnary
    samples = dict.fromkeys(sorted(set(file1 + file2)),'')
    samplesLen = {}

    # Fill sample dictionnary
    for i in samples.keys():

        tmp = open(os.path.join(config['dbDir'],i + '.txt'))
        samplesLen[i] = len(tmp.readlines())
        tmp.close()

        indexes = [x for x, y in enumerate(file1) if y == i]
        
        
        for j in indexes:
            if float(corr[j]) >= config['corrThreshold']:
                # Append the 2 samples implied in the correlation 
                samples[i] = samples[i] + file2[j] + ' '
                try:
                    samples[file2[j]] = samples[file2[j]] + i + ' '
                except KeyError:
                    print(file2[j])

    
    # write samples dictionnary to short output
    # Initialize the short outputfile 
    foutShort = open(os.path.join(config['repportDir'],
                config['runOrAlldb'] + 
                '-short-' +
                datetime.now().strftime("%Y-%m-%d") +
                '.txt'),
                'w')
    foutShort.write('file\tcorr>'+str(config['corrThreshold'])+'\n')

    for i in samples.keys():
        if samplesLen[i] >= config['minNbOfSNP']:
            if len(samples[i]) == 0:
                foutShort.write(i + '\t.\n')
            else:
                foutShort.write(i + '\t' + samples[i].strip() + '\n')
        else:
            foutShort.write(i + '\tnot enough SNP in this sample\n')

    # close input and output files
    foutShort.close()


if __name__ == '__main__':
    main()

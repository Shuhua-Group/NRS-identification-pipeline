//
//  rmcont.cpp
//  human_pangenome
//
//  Created by kongshuang on 03/07/2022.
//

#include "rmcont.h"
#include "logger.h"

#include <functional>
#include <regex>


// the file will stored in the related container and generate corresonding linux command output
void Read2CleanCon::build()
{
    Logger::get().info() << "Start building aligned/unaligned files for " << _samFilenames.size()<<" sam files";
    // 因为还在class的scope内，所以可以直接用这个scope的 private variable，但是如果要调用这个class内的函数，还是需要this->function
    if(!demo_exists(_outpath)){
        fs::create_directories(_outpath);
    }
    this->buildpath();
    
    std::function<void(const std::string& filepath)> buildfiles =
    [this](const std::string& filepath)
    {
        std::string IniEnv = Config::get("IniEnv");
        std::string AssembleTool = Config::get("Assembletool");
        auto pathstruct = _buildfiles.find(filepath); // 传入的量是我们构建build file体系用的sam文件的路径，做成build file的系统也方便我们的管理。
        //samfile = filename.substr(slash+1, filename.length())



        uint32_t statvalue5 = 0;
        uint32_t stateSum = 0;

        if(AssembleTool == "megahit")
        {                
            // Assemble all primary unmapped reads. Keep linked mates separately for end mapping.
            const auto reads = pathstruct.outputpath + "/unmapped_" + pathstruct.filename + ".fastq";
            const auto dir = pathstruct.contigfileDir;
            const auto megahit = Config::getOr("MegahitPath", "megahit");
            const auto command = IniEnv + " samtools fastq -n -f 4 -F 2304 " + filepath + " > " + reads
                + " && " + megahit + " -r " + reads + " -o " + dir
                + " && samtools fastq -n -f 4 -F 2312 " + filepath + " > " + dir + "/single.fastq"
                + " && samtools view -bh -f 8 -F 2308 -o " + pathstruct.linkageSamPopins + " " + filepath;
            stateSum = system(command.c_str());
        }
        else
        {
            std::string Popins = Config::get("PopinsPath");
            // The site build takes a full directory after -s. Upstream separates prefix and sample ID.
            const fs::path sampleDir(pathstruct.contigfileDir);
            const auto outputArgs = Config::getOr("PopinsLayout", "site") == "upstream"
                ? " -p " + sampleDir.parent_path().string() + " -s " + sampleDir.filename().string()
                : " -s " + pathstruct.contigfileDir;
            statvalue5 = system((Popins + " assemble" + outputArgs + " " + filepath).c_str());
            std::string InputFile = pathstruct.contigfileDir + "/assembly_final.contigs.fa";
            stateSum = statvalue5;
            if (stateSum == 0 && fileExists(InputFile)) {
                FastaLenSelect(InputFile, pathstruct.contigfile);
            } else {
                Logger::get().error() << "PopIns2 assembly failed or did not create " << InputFile;
                stateSum = 1;
            }
	    }

        if(stateSum != 0){
            _buildfiles.erase(filepath);
           _buildfails.insert(pathstruct.filename, stateSum);//因为这里cuckoo是multi thread safe，所以应该不需要写内存保护。
        }// remove files from the next step analysis.
    };
    // for bam files
    /*
    std::function<void(const std::string& filepath)> buildfilesBam =
    [this](const std::string& filepath)
    {
        auto pathstruct = _buildfiles.find(filepath);
        //samfile = filename.substr(slash+1, filename.length())
        uint32_t statvalue1 = system(("samtools fastq -f 12 " + filepath + " -1 " +  \
                    pathstruct.unalignedreads.first + " -2 " + pathstruct.unalignedreads.first ).c_str());
        uint32_t statvalue2 = system(("samtools fastq -f 68 -F 8 " + filepath + " > " +  pathstruct.matealignedreads.first).c_str());
        uint32_t statvalue3 = system(("samtools fastq -f 132 -F 8 " + filepath + " > " +  pathstruct.matealignedreads.second).c_str());
        uint32_t statvalue4 = system(("samtools view -h -f 8 -F 4 " + filepath+ " > " +  pathstruct.linkagesam).c_str());
        uint32_t statvalue5 = system(("megahit -r " + pathstruct.unalignedreads.first + " " + \
                     " " + pathstruct.unalignedreads.first + " " + pathstruct.matealignedreads.first + \
                     " " + pathstruct.matealignedreads.second + " " + "-o " + pathstruct.contigfile ).c_str());
        statvalue1  = statvalue1 + statvalue2 + statvalue3 + statvalue4 + statvalue5;
        _buildfails.insert(pathstruct.filename, statvalue1);
        if(statvalue1!=0) _buildfiles.erase(filepath); // remove files from the next step analysis.
    };
     */
    
    size_t threadnum = (size_t)std::atoi(Config::get("buildThread").c_str());
    size_t Steps = (size_t)std::atoi(Config::get("Steps").c_str());
    if(Steps == 0){
        processInParallel(_samFilenames, buildfiles, threadnum, true);
        uint16_t failnumber{};
        for (const auto& filename : _buildfails.lock_table())
        {
            if(filename.second != 0)
            {
                Logger::get().warning() << filename.first << " failed for build, please check file states";
                failnumber ++ ;
            }
        }
        Logger::get().warning() << "There are totally "<<failnumber << " files failed for build";
        }
}




void Read2CleanCon::buildpath(){
    // 改变分配体系，现在我对文件夹内的每一个sample都给一个文件夹，然后把产生的东西都放里面。
    Logger::get().info()<<"build paths for "<< _samFilenames.size() << " files" <<"\n";
    //std::string outBuildings = _outpath + "/hitContig";
    //fs::create_directories(outBuildings);
    for(auto fullpath : _samFilenames)
    {
        
        std::string dirpath;
        //std::string filename; // filename 应该就是sam之前的sample的name，也就是我们output的体系的时候写的文件的名字。
        size_t slash = fullpath.find_last_of("/");
        size_t dotPos = fullpath.rfind(".");
        //dirpath = filename.substr(0,slash);
        dirpath = fullpath.substr(0,slash);
        std::string filename(fullpath.c_str() + slash + 1, fullpath.c_str() + dotPos);
        
        std::string outBuildings = _outpath + "/pan_" + filename;
        fs::create_directories(outBuildings);
        
        buildfiles buildedfile(fullpath, dirpath, filename);
        buildedfile.getaligfiles(outBuildings);
        _buildfiles.insert(fullpath, buildedfile);
    }

}



void Read2CleanCon::rmcontFast()
{
    std::vector<std::string> Contigfiles;
    for (const auto& buildingfiles : _buildfiles.lock_table())  // buildfiles 中是我们的成功build的文件,这里用const 是因为这里同一个class里面的private，这里存疑！是否需要const
    {
        std::string contigfile = buildingfiles.second.contigfile ;
        std::string filename = buildingfiles.second.filename;
        buildfiles bfs = buildingfiles.second;
        //buildrmtfiles buildrmt(buildingfiles.second.contigfile, buildingfiles.second.filename);
        buildrmtfiles buildrmt(contigfile, filename, bfs);
        std::string outpath = _outpath + "/pan_" + filename;
        buildrmt.buildingpath(outpath);
        _buildrmtfiles.insert(contigfile, buildrmt);
        Contigfiles.push_back(contigfile);
    }
    std::function<void(const std::string& contigfilepath)> blastrmt =
    [this](const std::string& contigfilepath)
    {
        buildrmtfiles curbuild = _buildrmtfiles.find(contigfilepath);
        std::string Inienv = Config::get("IniEnv");
    // blast parallel
                
        
        uint32_t statvalue1 = system((Inienv + " blastn -query " + contigfilepath + " -db " + Config::get("fastBlastindex") \
                                       + " -out " + curbuild.blastRes + " -evalue " +  Config::get("evalue") \
                                       + " -outfmt " + Config::get("outfmt") + " -max_target_seqs " + Config::get("maxTargetSeqs") \
                                       + " -num_threads " + Config::get("blastNThread")).c_str());
        MapHdContigInfo contigs; // string -> Contiginfo // out the scope and then it will die! the memory will release
        //因为这个map是一个过程变量，不会设计到对内存的互相侵占，所以比较安全
        this->loadContig(contigs,curbuild.contigPath); //
        loadBlastfile(contigs, /*AcContigInfo*/ curbuild.blastRes); // 上一步所有的contig全部被读入，然后我们通过identity做一下筛选，的到
        // 上一步我们的 Blast文件其实已经在所有的 contiginfo里面写好了 identity 和 length的结果。
        writecleanContig(contigs, curbuild.cleanContig, curbuild.unmapRead, true);
 	uint32_t statvalue3 = system((Inienv + " samtools faidx " + curbuild.cleanContig ).c_str());       
    };
    size_t threadnum = (size_t)std::atoi(Config::get("blastThread").c_str());
    size_t Steps = (size_t)std::atoi(Config::get("Steps").c_str());
    if(Steps == 0 || Steps == 1){
        processInParallel(Contigfiles, blastrmt, threadnum, true);
    }
    
    
}



void Read2CleanCon::rmcont() // 填充cuckoohash，map::contigfilePath---vector of contig infomation
{
    //我不打算建立所有文件的contig的存储，这样耗内存太大，也没有意义，我打算直接按流的方式来处理。设置一些class中变量来记录流。
    //build file name system ，通过文件来定义流。如果中间部分失败记得把相关文件从name中删掉。
    // 两个build的系统都是 cuckoohash map 都是path对应相应的file struct，这个struct记录pipeline相关信息。
    std::vector<std::string> Contigfiles;
    for (const auto& buildingfiles : _buildfiles.lock_table())  // buildfiles 中是我们的成功build的文件,这里用const 是因为这里同一个class里面的private，这里存疑！是否需要const
    {
        std::string contigfile = buildingfiles.second.contigfile ;
        std::string filename = buildingfiles.second.filename;
        buildfiles bfs = buildingfiles.second;
        //buildrmtfiles buildrmt(buildingfiles.second.contigfile, buildingfiles.second.filename);
        buildrmtfiles buildrmt(contigfile, filename, bfs);
        std::string outpath = _outpath + "/pan_" + filename;
        buildrmt.buildingpath(outpath);
        _buildrmtfiles.insert(contigfile, buildrmt);
        Contigfiles.push_back(contigfile);
    }
    // load accessiontoid
    size_t Steps = (size_t)std::atoi(Config::get("Steps").c_str());
    if(Steps == 0 || Steps == 1){
        this->loadAccession();
        // load id to class file
        // 存放在_accession2id中，存放的是accssion id以及对应的taxid。
        this->loadLineage();
        // lineage 的信息存放在 _id2lineage中，对应的是taxid 以及对应的物种信息。
        //parallel plast
    }

    // parallel convert accession to id , then transfer the id to class information.
    std::function<void(const std::string& contigfilepath)> blastrmt =
    [this](const std::string& contigfilepath)
    {
        buildrmtfiles curbuild = _buildrmtfiles.find(contigfilepath);
    // blast parallel
        
        uint32_t statvalue2 = system(("if command -v module >/dev/null 2>&1; then module load blast; fi; blastn -query " + contigfilepath + " -db " + Config::get("blastindex") \
                                        + " -out " + curbuild.blastRes + " -evalue " +  Config::get("evalue") \
                                        + " -outfmt " + Config::get("outfmt") + " -max_target_seqs " + Config::get("maxTargetSeqs") \
                                        + " -num_threads " + Config::get("blastNThread")).c_str());
        //build vector of contigclass for all contigs in this contig file.
        // Read in contig file --> unordered map(with in this scope)
        // read in blast file --> unordered map(with in this scope)
        // match between contig and blast ; match between blast and accession; match between accession and lineage
        // every step update the fail function and remove contig which failed in the searching process.
        // or we could put these things into a class
        MapHdContigInfo contigs; // string -> Contiginfo // out the scope and then it will die! the memory will release
        
        this->loadContig(contigs,curbuild.contigPath); // 这里是建立了一个sample的所有的contig的info，即一个sample对应的所有的contig的Contiginfo。
        //上面建立的是一个unordered map， 这个map的key是这一条contig的name，这个map的value是这个contig的对应的ContigInfo。
        //MapAcVecContigInfo AcContigInfo;
        loadBlastfile(contigs, /*AcContigInfo*/ curbuild.blastRes); // 上一步所有的contig全部被读入，然后我们通过identity做一下筛选，的到
        buildContigclass(contigs); // 通过load的accession以及lineage的info 来补全contig的信息，每个contig的比对的物种的情况。
        writecleanContig(contigs, curbuild.cleanContig, curbuild.unmapRead, false);
    };
    size_t threadnum = (size_t)std::atoi(Config::get("endmapThread").c_str());
    
    if(Steps == 0 || Steps == 1){
        processInParallel(Contigfiles, blastrmt, threadnum, true);
    }
    


}

void Read2CleanCon::buildContigclass(MapHdContigInfo& ContigInforst/* MapAcVecContigInfo& AcContigInfo */) // for different contig file: build the info vector
{
    /*for(auto& vecContiginfo : AcContigInfo.lock_table())
    {
        if(_accession2id.contains(vecContiginfo.first))
        {
            for(auto i : vecContiginfo.second)
            {
                i.haveAcinfo = true;
            }
        }
    }*/
    // new features !!!!!!! add NcbiKeyWord which is used to select specific species
    std::string keyword = Config::get("NcbiKeyWord");
    std::vector<std::string> keyWords = split(keyword, '-');
    

    for(auto& StContiginfo : ContigInforst)  //st : structure
    {
        if(_accession2id.contains(StContiginfo.second.accession))
        {
            StContiginfo.second.haveAcinfo = true;
            StContiginfo.second.taxid = _accession2id.find(StContiginfo.second.accession);
        }
        else
        { // searching from internet
        // 网络不连通！暂时省略这一步
//            size_t searchID = searchNcbi(StContiginfo.second.accession);
            size_t searchID = 0 ; 
            if(searchID != 0){
                StContiginfo.second.taxid = searchID;
                StContiginfo.second.haveAcinfo = true;
            }
        }
        if(StContiginfo.second.haveAcinfo == true){
            if(_id2lineage.contains(StContiginfo.second.taxid))
            {
                StContiginfo.second.classinfo = _id2lineage.find(StContiginfo.second.taxid);
                StContiginfo.second.haveClassInfo = true;
                /*
                if (std::regex_match(StContiginfo.second.classinfo.c_str(), std::regex("genus:Homo")) |
                    std::regex_match(StContiginfo.second.classinfo.c_str(), std::regex("order:Primates")))
                {
                    StContiginfo.second.isnovel = true;
                }
                */
               for(auto keyword:keyWords)
               {
                    if(std::regex_match(StContiginfo.second.classinfo.c_str(), std::regex(".*:" + keyword + ";.*")))
                    {
                        StContiginfo.second.isnovel = true;
                    }
               }

            }
        }
    }
}


void Read2CleanCon::loadAccession()
{
    // 读取accession文件，用于去污染，文件一共四列：accession，accession.version，taxid，gi，tab分隔符
    // 形式大概是：A00001 A00001.1 10641 58418
    // 文件的读取模式是逐行读取到read -> nextline中，然后对nextline进行判断。
    std::string accessionfile = Config::get("accession");
    size_t BUF_SIZE = 32 * 1024 * 1024;
    char* rawBuffer = new char[BUF_SIZE];
    auto* fd = gzopen(accessionfile.c_str(),"rb");
    if(!fd)
    {
        delete[] rawBuffer;
        throw ParseException("Can't open accession2taxid file "); //没有测试过！！！！
    }
    int lineNo = 1;
    std::string nextLine;
    try
    {
        while(!gzeof(fd))
        {
            for(;;)
            {  // gzget会读取换行符之前的或者buff size-1这么多的内容
                char* read = gzgets(fd, rawBuffer, BUF_SIZE);
                if(!read) break;
                nextLine += read;
                if(nextLine.empty()) break;
                if(nextLine.back() == '\n')
                {
                    nextLine.pop_back();
                    break;
                }
            }
            if(nextLine.empty()) continue;
            if(nextLine.back() == '\r') nextLine.pop_back();
            if(nextLine[0] == '#' || lineNo == 1 )
            {
                nextLine.clear();
                lineNo++;
                continue;
            }
            else
            {
                std::vector<std::string> x = split(nextLine, '\t');
                _accession2id.insert(x[0], std::atoi(x[2].c_str()));
            }
            ++lineNo;
            nextLine.clear();
        }
    }
    catch(...)
    {
        gzclose(fd);
        throw ParseException("read in accession file error, please check again.");//！没有测试过
    }
    delete[] rawBuffer;
    gzclose(fd);
}



void Read2CleanCon::loadLineage()
{
    //lineage文件格式比较特殊，它是 tab|tab 作为分隔符，一共有9列，对应着accession id 相应的物种信息。
    std::string accessionfile = Config::get("lineage");
    size_t BUF_SIZE = 32 * 1024 * 1024;
    char* rawBuffer = new char[BUF_SIZE];
    auto* fd = gzopen(accessionfile.c_str(),"rb");
    if(!fd)
    {
        delete[] rawBuffer;
        throw ParseException("Can't open accession2taxid file "); 
    }
    int lineNo = 1;
    std::string nextLine;
    try
    {
        while(!gzeof(fd))
        {
            for(;;)
            {
                char* read = gzgets(fd, rawBuffer, BUF_SIZE);
                if(!read) break;
                nextLine += read;
                if(nextLine.empty()) break;
                if(nextLine.back() == '\n')
                {
                    nextLine.pop_back();
                    break;
                }
            }
            if(nextLine.empty()) continue;
            if(nextLine.back() == '\r') nextLine.pop_back();
            if(lineNo == 1 )
            {
                nextLine.clear();
                lineNo++;
                continue;
            }
            else
            {
                std::regex e1("\\t\\|\\t"); // slash slash plus character是c++风格的转义字符
                std::string re1 = std::regex_replace(nextLine.c_str(), e1, "-");
                std::regex e2("\\t\\|");
                std::string re2 = std::regex_replace(re1.c_str(), e2, "-");
                //std::cout<< re2 <<"\n";
                std::vector<std::string> x = split(re2, '-');
                std::string res;
                res = "name:" + x[1] + "; species:" + x[2] + "; " + "genus:" + x[3] + "; " + "family:" + x[4] +
                        "; " + "order:" + x[5] + "; " + "class:" + x[6] + "; " + "phylum:" +
                        x[7] + "; " + "kingdom:" + x[8] + "; " + "superkingdom:" + x[9] + "; ";
                _id2lineage.insert(std::atoi(x[0].c_str()), res);

            }
            ++lineNo;
            nextLine.clear();
        }
    }
    catch(...)
    {
        gzclose(fd);
        throw ParseException("read in accession file error, please check again.");
    }
    delete[] rawBuffer;
    gzclose(fd);
}



void Read2CleanCon::loadContig(MapHdContigInfo& ContigInfos, const std::string& contigpath)
{

    size_t BUF_SIZE = 32 * 1024 * 1024;
    char* rawBuffer = new char[BUF_SIZE];
    auto* fd = gzopen(contigpath.c_str(),"rb");
    //std::vector<ContigInfo> v1;
    if(!fd)
    {
        delete[] rawBuffer;
        throw ParseException("Can't open contig files"); //没有测试过！！！！
    }
    int lineNo = 1;
    std::string nextLine;
    std::string header;
    std::string sequence;
    try
    {
        while(!gzeof(fd))
        {
            for(;;)
            {
                char* read = gzgets(fd, rawBuffer, BUF_SIZE);
                if(!read) break;
                nextLine += read;
                if(nextLine.empty()) break;
                if(nextLine.back() == '\n')
                {
                    nextLine.pop_back();
                    break;
                }
            }
            if(nextLine.empty()) continue;
            if(nextLine.back() == '\r') nextLine.pop_back();

            if(nextLine[0] == '>' )
            {
                if(!header.empty())
                {
                    if (sequence.empty()) throw ParseException("empty sequence error"); // when something throw
                    header.clear();
                    sequence.clear();
                }
                header = nextLine.erase(0,1);
            }
            else
            {
                std::copy(nextLine.begin(), nextLine.end(),
                          std::back_inserter(sequence));
                
                ContigInfo c1;
                std::vector<std::string> x1 = split(header, ' ');
                
                c1.contigname = x1[0]; // remove larger than sigh
                
                c1.contigSequence = sequence;
                //v1.push_back(c1);
                ContigInfos.insert({c1.contigname, c1});
                sequence.clear();
                header.clear();
            }
            ++lineNo;
            nextLine.clear();
        }
    }
    catch(...)
    {
        gzclose(fd);
        throw ParseException("read in accession file error, please check again.");//！没有测试过
    }
    delete[] rawBuffer;
    gzclose(fd);

}
//void loadBlastfile(contigs, AcContigInfo, curbuild.contigPath);

void Read2CleanCon::loadBlastfile(MapHdContigInfo& ContigInfos, /* MapAcVecContigInfo& AcContigInfo */ const std::string& blastpath)
{
    size_t BUF_SIZE = 32 * 1024 * 1024;
    char* rawBuffer = new char[BUF_SIZE];
    auto* fd = gzopen(blastpath.c_str(),"rb");

    if(!fd)
    {
        delete[] rawBuffer;
        throw ParseException("Can't open contig files "); //没有测试过！！！！
    }
    int lineNo = 1;
    std::string nextLine;
    std::string header;
    std::string sequence;
    try
    {
        while(!gzeof(fd))
        {
            for(;;)
            {
                char* read = gzgets(fd, rawBuffer, BUF_SIZE);
                if(!read) break;
                nextLine += read;
                if(nextLine.empty()) break;
                if(nextLine.back() == '\n')
                {
                    nextLine.pop_back();
                    break;
                }
            }
            if(nextLine.empty()) continue;
            if(nextLine.back() == '\r') nextLine.pop_back();

            if(nextLine[0] == '#' )
            {
                nextLine.clear();
                lineNo++;
                continue;
            }
            else
            {
                std::vector<std::string> x1 = split(nextLine, '\t'); //x10是 contig name
                std::vector<std::string> x2 = split(x1[1], '.'); // x2[0]是 xxx, x[1]是 单个数字
                //ContigInfos.at(x1[0]).haveBlastAc = true;
                ContigInfos.at(x1[0]).accession = x2[0] ;
//                std::vector<ContigInfo>    v1 = {ContigInfos.at(x1[0])}
//                AcContigInfo.upsert(x2[0],
//                    [](std::vector<ContigInfo>& v){v.push_back(ContigInfos.at(x1[0]))}, v1);
                double identity = std::atof(x1[2].c_str());
                double length =std::atof(x1[3].c_str());
                ContigInfos.at(x1[0]).blastIdentity = identity;
                ContigInfos.at(x1[0]).balstLength = length;
                if(identity >= std::atof(Config::get("blastIdentity").c_str()) & length >= std::atof(Config::get("blastLength").c_str()) ){
                    ContigInfos.at(x1[0]).haveBlastAc = true;
                }
            }
            ++lineNo;
            nextLine.clear();
        }
    }
    catch(...)
    {
        gzclose(fd);
        throw ParseException("read in accession file error, please check again."); //！没有测试过
    }
    delete[] rawBuffer;
    gzclose(fd);

}

void Read2CleanCon::writecleanContig(MapHdContigInfo& ContigInfos, std::string& outputname, std::string& outUnmap, const bool isFast)// 这里是写到clean contig里面
{
    FILE* fout = fopen(outputname.c_str(), "w");
    if (!fout) throw std::runtime_error("Can't open " + outputname);
    
    FILE* foutUnmap = fopen(outUnmap.c_str(), "w");
    if (!foutUnmap) throw std::runtime_error("Can't open " + outUnmap);
    
    
    Logger::get().debug()<< "Writing clean Contigs";
    for(const auto& Stcontig : ContigInfos)
    {
        bool writeInfo = false;
        if(!isFast){
            writeInfo = Stcontig.second.haveAcinfo & Stcontig.second.haveBlastAc & Stcontig.second.haveClassInfo & Stcontig.second.isnovel ;
        }
        else{
            writeInfo = Stcontig.second.haveBlastAc;
        }
        if(writeInfo){
            std::string header = '>' + Stcontig.second.contigname + "\n";
            std::string sequence = Stcontig.second.contigSequence + "\n";
            fwrite(header.data(), sizeof(header.data()[0]),
                   header.size(),fout);
            fwrite(sequence.data(), sizeof(sequence.data()[0]),
                   sequence.size(),fout);
        }
        else{
            std::string header = '>' + Stcontig.second.contigname + "\n";
            std::string sequence = Stcontig.second.contigSequence + "\n";
            fwrite(header.data(), sizeof(header.data()[0]),
                   header.size(),foutUnmap);
            fwrite(sequence.data(), sizeof(sequence.data()[0]),
                   sequence.size(),foutUnmap);
        }

    }
    fclose(fout);
    fclose(foutUnmap);
}


size_t Read2CleanCon::searchNcbi(std::string& accessionId)
{
//    下面的代码因为网络访问问题而暂时搁置(a song called huahai, for those broken hearts)
//    std::string web = "https://www.ncbi.nlm.nih.gov/nuccore/" + accessionId;
    std::string web = "https://www.mulanci.org/lyric/sl114574/";
    std::string httpText;
    httpText = curlGetHtmlSource(web);
    std::regex const e{".*ORGANISM=(\\d+)&amp.*"};
    std::smatch sm;
    if(std::regex_search(httpText.cbegin(),httpText.cend(),sm,e)){
       // std::cout << sm[1] << "\n";
        std::istringstream iss(sm[1]); // convert string to  size_t and return
        size_t accessionID;
        iss >> accessionID;
        return accessionID;
    }
    else{
        return 0;
    };

}

MapHdBuildMap Read2CleanCon::buildEndmap()
{
    MapHdBuildMap buildedmap;
    for (const auto& buildingrmt : _buildrmtfiles.lock_table())
    {
        std::string filename = buildingrmt.second.firstStageBuildfile.filename;
        std::string outpath = _outpath + "/pan_" + filename + "/";
        std::string cleanContig = buildingrmt.second.cleanContig;
        buildfiles bdf = buildingrmt.second.firstStageBuildfile;
        buildMapinfo buildmap(cleanContig, bdf, outpath, filename); // 把sample的名字输进去，方便构建
        buildmap.buildingmap();
        buildedmap.insert(cleanContig, buildmap);
    }
    return buildedmap;
}

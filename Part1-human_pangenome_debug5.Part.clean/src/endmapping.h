//
//  endmapping.hpp
//  human_pangenome
//
//  Created by kongshuang on 03/07/2022.
//

#ifndef endmapping_hpp
#define endmapping_hpp

/* utils.h
#include <vector>
#include <algorithm>
#include <sstream>
#include <execinfo.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <dirent.h>
#include <unistd.h> config.h
#include <unordered_map>
#include <fstream>
#include "logger.h"
#include "utils.h"

#include <iostream> logger.h
#include <fstream>
#include <ctime>
#include <stdexcept>
*/
/* rmcont.h
#include "parallel.h"
#include "cuckoohash_map.hh"
#include "stdc++.h"
#include "config.h"
#include "utils.h"
#include <utility>
#include <stdlib.h>
#include <zlib.h>
#include <unordered_map>
#include <iterator>
#include <algorithm>
#include <cstdlib>
#include <regex>
#include <sstream> // string to size_t in curl
*/
// typedef std::unordered_map<std::string, ContigInfo> MapHdContigInfo;

#include "utils.h"
#include "rmcont.h"

using ChromosomeLengths = std::unordered_map<std::string, int>;
ChromosomeLengths readChromosomeLengths(const std::string& referenceFasta);

typedef std::vector<std::pair<int,int>> deltaMatch; // 记录delta的情况。前面俩是ref--G38，match的情况，后面俩是序列match的情况。

typedef std::pair<std::string,std::string> endRegions;
/* 这个是文件，pair 的 contig和ref的区域的文件。
 一个contig可能有很多的contig 和ref的 region的pair。
 一个contig的end只能有一个区域可以用，因为我们的判断标准里面，如果这个区域大于2k，那么可能判定就是不能用
*/
struct ContigLine{
    ContigLine(std::string IncontigName, std::string Inchr, uint32_t InChrStart, uint32_t InchrEnd, std::string InLinkRead, uint32_t IncontigStart, uint32_t IncontigEnd, std::string InstrandContig, std::string InstrandRef, bool InisRight):
    LinecontigName(IncontigName),chr(Inchr), chrStart(InChrStart), chrEnd(InchrEnd), LinkRead(InLinkRead),
    contigStart(IncontigStart), contigEnd(IncontigEnd), strandContig(InstrandContig),strandRef(InstrandRef),isRight(InisRight){}
    ContigLine(){
        LinecontigName = "NONE";
    }
    std::string LinecontigName;
    std::string chr;
    uint32_t chrStart;
    uint32_t chrEnd;
    std::string LinkRead;
    uint32_t contigStart;
    uint32_t contigEnd;
    std::string strandContig; // 这个是我们的link map到contig的正义还是反义链以及
    std::string strandRef;
    bool isRight;
};

struct matchInfo{
    matchInfo(const int& InsertPoint, const bool& Reverse):
    InsertPoint(InsertPoint),Reverse(Reverse){}
    matchInfo(){}
    
    void setRef(const int& InRefLen, const int& InRefStart, const int& InRefEnd){
        RefLen = InRefLen;
        RefStart = InRefStart;
        RefEnd = InRefEnd;

    }
    void setRef2(const std::string& InrefName, const int& InRefSTART, const int&InRefEND){
        refName = InrefName;
        RefSTART = InRefSTART;
        RefEND = InRefEND;
    }
    void setContig(const int& IncontigIns, const int& IncontigStart,const int& IncontigEnd){
        contigMatchIns = IncontigIns;
        contigStart = IncontigStart;
        contigEnd = IncontigEnd;
    }
    int contigMatchIns;
    int InsertPoint;
    bool Reverse;
    int RefLen;
    int RefStart; // 这个是用reference的left的point加上 match的ref的start的position
    int RefEnd; // 这个是ref的left point加上match的match ref的end position，
    //int contigLen;
    int contigStart;
    int contigEnd;
    std::string refName;
    
    int RefSTART; // 不同于上面两个，这两个是整个ref的start和end；上面的ref的start和end 是match的start和end
    int RefEND;
};

struct ContigMapInfo{
    ContigMapInfo(std::string& IncontigName, uint32_t Inlength, std::vector<ContigLine> InContigLinkMap, std::string InoutPath):
    ContigName(IncontigName),exRightRegion(false),exLeftRegion(false),exBothRegion(false), contigLength(Inlength), contigLinkMap(InContigLinkMap), outPath(InoutPath), leftMatch(false), rightMatch(false),BothMatch(false){}
    std::string ContigName;
    endRegions leftRegion;
    endRegions rightRegion;
    bool exRightRegion;
    bool exLeftRegion;
    bool exBothRegion;
    
    uint32_t contigLength;
    std::string contigEndInfo;
    
    std::string outPath;
    
    std::string rightDelta; // 这个是存放delta 文件的路径。
    std::string filtedRightDelta;
    std::string leftDelta;
    std::string filtedLeftDelta;
    
    bool leftMatch;
    matchInfo leftMatchInfo;
    bool rightMatch;
    matchInfo rightMatchInfo;
    
    std::pair<std::vector<int>, std::vector<int>> leftInsertSitua;
    std::pair<std::vector<int>, std::vector<int>> rightInsertSitua;
    
    bool BothMatch;
    
    void ConstructRegion(uint32_t chrRegion, uint32_t contigRegion, std::string& cleanContig, const ChromosomeLengths& chromosomeLengths); // 向endRegions中填东西，同时确定是否存在left；right的region。
    std::pair<std::vector<int>,  std::vector<int>> getRegionMatch(const bool& Right);
    /* 在这里第一个要做的事情就是从我们construct的region的文件使用numer进行比对的到delta，然后filter delta，然后
     将delta筛一下，然后读入delta，根据条件对match进行筛选并写到相应的地方，然后我们把同一个contig的end写到同一个目录下面。
     */
    std::vector<ContigLine> contigLinkMap ; // 这个是对contig的link map 情况的如实的记录，也是我们在读取的环节主要做的事情
};

typedef std::unordered_map<std::string, ContigMapInfo> MpContigMapinfo; //这个主要是用于记录每个sample的contig的，first是contig的name，后面是contig相应的info



class Endmapping
{
public:
    class ParseException : public std::runtime_error // 这个class还没有测试过！！！！！！
    {
    public:
        ParseException(const std::string & what):
            std::runtime_error(what)
        {}
    };
    Endmapping(Read2CleanCon rd2con, const ChromosomeLengths& chromosomeLengths): // 使用引用的时候，cuckoohashmap有不兼容的问题！ ？ 为什么？
    _rd2con(rd2con), _chromosomeLengths(chromosomeLengths){}
    void buildMapping();
    void Endmap();
    MpContigMapinfo contigMapping(std::string& mateRegionTxt,int32_t contigTailRange, int32_t chrRange,int32_t mapContigTail, std::string& output, std::string& cleanContig);
    void writeoutput(std::vector<std::string>& v1,std::string& outPath);
    //void writeBothEnd(std::string& outPath);
private:
    MapHdBuildMap _buildmap;
    //cuckoohash_map<std::string, buildrmtfiles> _buildmappingfiles;
    Read2CleanCon _rd2con;
    const ChromosomeLengths& _chromosomeLengths;
};

/*
struct CountValue{
    CountValue(uint32_t InchrStart, int Incount, bool InisRight):
    count(Incount){
        isRight.push_back(InisRight);
        chrStart.push_back(InchrStart);
    }
    std::vector<bool> isRight;
    std::vector<uint32_t> chrStart;
    int count;
};  //这个是我们判断contig information的时候用的。
*/


#endif /* endmapping_hpp */

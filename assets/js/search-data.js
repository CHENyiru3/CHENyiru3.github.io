// get the ninja-keys element
const ninja = document.querySelector('ninja-keys');

// add the home and posts menu items
ninja.data = [{
    id: "nav-about",
    title: "About",
    section: "Navigation",
    handler: () => {
      window.location.href = "/";
    },
  },{id: "nav-research-radar",
          title: "Research Radar",
          description: "Curated academic research recommendations for spatial omics, computational immunology, biomedical AI, oncology, and drug discovery.",
          section: "Navigation",
          handler: () => {
            window.location.href = "/research-radar/";
          },
        },{id: "nav-tech-blog",
          title: "Tech Blog",
          description: "Notes on tooling, engineering, and computational workflows.",
          section: "Navigation",
          handler: () => {
            window.location.href = "/tech-blog/";
          },
        },{id: "nav-life",
          title: "Life",
          description: "Beyond the lab — interests, hobbies, and what drives me",
          section: "Navigation",
          handler: () => {
            window.location.href = "/life/";
          },
        },{id: "post-ai-engineering-mindsets-and-practices-for-computational-biologists-part-i",
        
          title: "AI Engineering Mindsets and Practices for Computational Biologists (Part I)",
        
        description: "Exploring how Spec-Driven Development shifts AI-assisted coding from vibe coding to controlled system building, and why this engineering mindset matters deeply for computational biologists.",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2026/ai-engineering-mindsets-computational-biologists-part-1/";
          
        },
      },{id: "post-how-the-research-radar-works-an-automated-literature-curation-pipeline-not-just-for-fun",
        
          title: "How the Research Radar Works: An Automated Literature Curation Pipeline (Not Just for...",
        
        description: "A behind-the-scenes look at the automated pipeline that scans academic RSS feeds, curates recommendations with AI, and renders a daily research digest — from cron jobs to Jekyll templates.",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2026/how-research-radar-works/";
          
        },
      },{id: "post-a-post-that-can-be-cited",
        
          title: "a post that can be cited",
        
        description: "this is what a post that can be cited looks like",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2024/post-citation/";
          
        },
      },{id: "post-a-post-with-tikzjax",
        
          title: "a post with TikZJax",
        
        description: "this is what included TikZ code could look like",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2023/tikzjax/";
          
        },
      },{id: "post-post-bibliography",
        
          title: "Post Bibliography",
        
        description: "",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2023/post-bibliography/";
          
        },
      },{id: "post-a-post-with-jupyter-notebook",
        
          title: "a post with jupyter notebook",
        
        description: "an example of a blog post with jupyter notebook",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2023/jupyter-notebook/";
          
        },
      },{id: "post-a-post-with-table-of-contents-on-a-sidebar",
        
          title: "a post with table of contents on a sidebar",
        
        description: "an example of a blog post with table of contents on a sidebar",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2023/sidebar-table-of-contents/";
          
        },
      },{id: "post-displaying-beautiful-tables-with-bootstrap-tables",
        
          title: "displaying beautiful tables with Bootstrap Tables",
        
        description: "an example of how to use Bootstrap Tables",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2023/tables/";
          
        },
      },{id: "post-a-post-with-table-of-contents",
        
          title: "a post with table of contents",
        
        description: "an example of a blog post with table of contents",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2023/table-of-contents/";
          
        },
      },{id: "post-a-post-with-math",
        
          title: "a post with math",
        
        description: "an example of a blog post with some math",
        section: "Posts",
        handler: () => {
          
            window.location.href = "/blog/2015/math/";
          
        },
      },{id: "books-the-godfather",
          title: 'The Godfather',
          description: "",
          section: "Books",handler: () => {
              window.location.href = "/books/the_godfather/";
            },},{id: "news-started-a-new-independent-research-project-on-spatialtcr-focused-on-building-an-integrated-platform-for-spatial-t-cell-receptor-sequencing",
          title: '🚀 Started a new independent research project on SpatialTCR, focused on building an...',
          description: "",
          section: "News",},{id: "news-spatialmeta-paper-accepted",
          title: 'SpatialMETA Paper Accepted',
          description: "",
          section: "News",handler: () => {
              window.location.href = "/news/announcement_2/";
            },},{id: "news-best-poster-presentation-award-at-gpb-omics-amp-amp-bioinformatics-frontiers-symposium-for-our-spatialtcr-project",
          title: '🏆 Best Poster Presentation Award at GPB Omics &amp;amp;amp; Bioinformatics Frontiers Symposium for...',
          description: "",
          section: "News",},{id: "news-duke-nus-phd-offer-accepted",
          title: 'Duke-NUS PhD Offer Accepted',
          description: "",
          section: "News",handler: () => {
              window.location.href = "/news/announcement_4/";
            },},{id: "projects-spatialmeta",
          title: 'SpatialMETA',
          description: "Integrating Cross-Sample and Cross-Modality Data for Spatial Transcriptomics and Metabolomics with CVAE",
          section: "Projects",handler: () => {
              window.location.href = "/projects/1_spatialmeta/";
            },},{id: "projects-spatialtcr",
          title: 'SpatialTCR',
          description: "An integrated platform for high-resolution spatial sequencing of T cell receptor repertoires",
          section: "Projects",handler: () => {
              window.location.href = "/projects/2_spatialtcr/";
            },},{id: "projects-feast",
          title: 'FEAST',
          description: "Simulation and interpolation of spatial transcriptomics from parameter cloud",
          section: "Projects",handler: () => {
              window.location.href = "/projects/3_stmulator/";
            },},{id: "projects-temsomap",
          title: 'TemSOMap',
          description: "Mapping lineage-resolved scRNA-seq data with spatial transcriptomics",
          section: "Projects",handler: () => {
              window.location.href = "/projects/4_temsomap/";
            },},{id: "research_radar-research-radar-2026-04-28",
          title: 'Research Radar — 2026-04-28',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-04-28/";
            },},{id: "research_radar-research-radar-2026-04-29",
          title: 'Research Radar — 2026-04-29',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-04-29/";
            },},{id: "research_radar-research-radar-2026-04-30",
          title: 'Research Radar — 2026-04-30',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-04-30/";
            },},{id: "research_radar-research-radar-2026-05-01",
          title: 'Research Radar — 2026-05-01',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-01/";
            },},{id: "research_radar-research-radar-2026-05-02",
          title: 'Research Radar — 2026-05-02',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-02/";
            },},{id: "research_radar-research-radar-2026-05-03",
          title: 'Research Radar — 2026-05-03',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-03/";
            },},{id: "research_radar-research-radar-2026-05-04",
          title: 'Research Radar — 2026-05-04',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-04/";
            },},{id: "research_radar-research-radar-2026-05-05",
          title: 'Research Radar — 2026-05-05',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-05/";
            },},{id: "research_radar-research-radar-2026-05-06",
          title: 'Research Radar — 2026-05-06',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-06/";
            },},{id: "research_radar-research-radar-2026-05-07",
          title: 'Research Radar — 2026-05-07',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-07/";
            },},{id: "research_radar-research-radar-2026-05-08",
          title: 'Research Radar — 2026-05-08',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-08/";
            },},{id: "research_radar-research-radar-2026-05-09",
          title: 'Research Radar — 2026-05-09',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-09/";
            },},{id: "research_radar-research-radar-2026-05-10",
          title: 'Research Radar — 2026-05-10',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-10/";
            },},{id: "research_radar-research-radar-2026-05-11",
          title: 'Research Radar — 2026-05-11',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-11/";
            },},{id: "research_radar-research-radar-2026-05-12",
          title: 'Research Radar — 2026-05-12',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-12/";
            },},{id: "research_radar-research-radar-2026-05-14",
          title: 'Research Radar — 2026-05-14',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-14/";
            },},{id: "research_radar-research-radar-2026-05-15",
          title: 'Research Radar — 2026-05-15',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-15/";
            },},{id: "research_radar-research-radar-2026-05-16",
          title: 'Research Radar — 2026-05-16',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-16/";
            },},{id: "research_radar-research-radar-2026-05-17",
          title: 'Research Radar — 2026-05-17',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-17/";
            },},{id: "research_radar-research-radar-2026-05-18",
          title: 'Research Radar — 2026-05-18',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-18/";
            },},{id: "research_radar-research-radar-2026-05-19",
          title: 'Research Radar — 2026-05-19',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-19/";
            },},{id: "research_radar-research-radar-2026-05-20",
          title: 'Research Radar — 2026-05-20',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-20/";
            },},{id: "research_radar-research-radar-2026-05-21",
          title: 'Research Radar — 2026-05-21',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-21/";
            },},{id: "research_radar-research-radar-2026-05-23",
          title: 'Research Radar — 2026-05-23',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-23/";
            },},{id: "research_radar-research-radar-2026-05-24",
          title: 'Research Radar — 2026-05-24',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-24/";
            },},{id: "research_radar-research-radar-2026-05-25",
          title: 'Research Radar — 2026-05-25',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-25/";
            },},{id: "research_radar-research-radar-2026-05-27",
          title: 'Research Radar — 2026-05-27',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-27/";
            },},{id: "research_radar-research-radar-2026-05-28",
          title: 'Research Radar — 2026-05-28',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-28/";
            },},{id: "research_radar-research-radar-2026-05-29",
          title: 'Research Radar — 2026-05-29',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-29/";
            },},{id: "research_radar-research-radar-2026-05-31",
          title: 'Research Radar — 2026-05-31',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-05-31/";
            },},{id: "research_radar-research-radar-2026-06-01",
          title: 'Research Radar — 2026-06-01',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-01/";
            },},{id: "research_radar-research-radar-2026-06-02",
          title: 'Research Radar — 2026-06-02',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-02/";
            },},{id: "research_radar-research-radar-2026-06-03",
          title: 'Research Radar — 2026-06-03',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-03/";
            },},{id: "research_radar-research-radar-2026-06-04",
          title: 'Research Radar — 2026-06-04',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-04/";
            },},{id: "research_radar-research-radar-2026-06-07",
          title: 'Research Radar — 2026-06-07',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-07/";
            },},{id: "research_radar-research-radar-2026-06-10",
          title: 'Research Radar — 2026-06-10',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-10/";
            },},{id: "research_radar-research-radar-2026-06-11",
          title: 'Research Radar — 2026-06-11',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-11/";
            },},{id: "research_radar-research-radar-2026-06-12",
          title: 'Research Radar — 2026-06-12',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-12/";
            },},{id: "research_radar-research-radar-2026-06-13",
          title: 'Research Radar — 2026-06-13',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-13/";
            },},{id: "research_radar-research-radar-2026-06-14",
          title: 'Research Radar — 2026-06-14',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-14/";
            },},{id: "research_radar-research-radar-2026-06-15",
          title: 'Research Radar — 2026-06-15',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-15/";
            },},{id: "research_radar-research-radar-2026-06-17",
          title: 'Research Radar — 2026-06-17',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-17/";
            },},{id: "research_radar-research-radar-2026-06-18",
          title: 'Research Radar — 2026-06-18',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-18/";
            },},{id: "research_radar-research-radar-2026-06-20",
          title: 'Research Radar — 2026-06-20',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-20/";
            },},{id: "research_radar-research-radar-2026-06-21",
          title: 'Research Radar — 2026-06-21',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-21/";
            },},{id: "research_radar-research-radar-2026-06-22",
          title: 'Research Radar — 2026-06-22',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-22/";
            },},{id: "research_radar-research-radar-2026-06-24",
          title: 'Research Radar — 2026-06-24',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-24/";
            },},{id: "research_radar-research-radar-2026-06-25",
          title: 'Research Radar — 2026-06-25',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-25/";
            },},{id: "research_radar-research-radar-2026-06-26",
          title: 'Research Radar — 2026-06-26',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-26/";
            },},{id: "research_radar-research-radar-2026-06-27",
          title: 'Research Radar — 2026-06-27',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-27/";
            },},{id: "research_radar-research-radar-2026-06-29",
          title: 'Research Radar — 2026-06-29',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-29/";
            },},{id: "research_radar-research-radar-2026-06-30",
          title: 'Research Radar — 2026-06-30',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-06-30/";
            },},{id: "research_radar-research-radar-2026-07-01",
          title: 'Research Radar — 2026-07-01',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-01/";
            },},{id: "research_radar-research-radar-2026-07-02",
          title: 'Research Radar — 2026-07-02',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-02/";
            },},{id: "research_radar-research-radar-2026-07-03",
          title: 'Research Radar — 2026-07-03',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-03/";
            },},{id: "research_radar-research-radar-2026-07-17",
          title: 'Research Radar — 2026-07-17',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-17/";
            },},{id: "research_radar-research-radar-2026-07-19",
          title: 'Research Radar — 2026-07-19',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-19/";
            },},{id: "research_radar-research-radar-2026-07-21",
          title: 'Research Radar — 2026-07-21',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-21/";
            },},{id: "research_radar-research-radar-2026-07-22",
          title: 'Research Radar — 2026-07-22',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-22/";
            },},{id: "research_radar-research-radar-2026-07-23",
          title: 'Research Radar — 2026-07-23',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-23/";
            },},{id: "research_radar-research-radar-2026-07-26",
          title: 'Research Radar — 2026-07-26',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-26/";
            },},{id: "research_radar-research-radar-2026-07-27",
          title: 'Research Radar — 2026-07-27',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-27/";
            },},{id: "research_radar-research-radar-2026-07-28",
          title: 'Research Radar — 2026-07-28',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-28/";
            },},{id: "research_radar-research-radar-2026-07-30",
          title: 'Research Radar — 2026-07-30',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-07-30/";
            },},{id: "research_radar-research-radar-2026-08-04",
          title: 'Research Radar — 2026-08-04',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-04/";
            },},{id: "research_radar-research-radar-2026-08-05",
          title: 'Research Radar — 2026-08-05',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-05/";
            },},{id: "research_radar-research-radar-2026-08-06",
          title: 'Research Radar — 2026-08-06',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-06/";
            },},{id: "research_radar-research-radar-2026-08-07",
          title: 'Research Radar — 2026-08-07',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-07/";
            },},{id: "research_radar-research-radar-2026-08-08",
          title: 'Research Radar — 2026-08-08',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-08/";
            },},{id: "research_radar-research-radar-2026-08-13",
          title: 'Research Radar — 2026-08-13',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-13/";
            },},{id: "research_radar-research-radar-2026-08-14",
          title: 'Research Radar — 2026-08-14',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-14/";
            },},{id: "research_radar-research-radar-2026-08-15",
          title: 'Research Radar — 2026-08-15',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-15/";
            },},{id: "research_radar-research-radar-2026-08-16",
          title: 'Research Radar — 2026-08-16',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-16/";
            },},{id: "research_radar-research-radar-2026-08-20",
          title: 'Research Radar — 2026-08-20',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-20/";
            },},{id: "research_radar-research-radar-2026-08-22",
          title: 'Research Radar — 2026-08-22',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-22/";
            },},{id: "research_radar-research-radar-2026-08-23",
          title: 'Research Radar — 2026-08-23',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-23/";
            },},{id: "research_radar-research-radar-2026-08-25",
          title: 'Research Radar — 2026-08-25',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-25/";
            },},{id: "research_radar-research-radar-2026-08-26",
          title: 'Research Radar — 2026-08-26',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-26/";
            },},{id: "research_radar-research-radar-2026-08-29",
          title: 'Research Radar — 2026-08-29',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-29/";
            },},{id: "research_radar-research-radar-2026-08-30",
          title: 'Research Radar — 2026-08-30',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-30/";
            },},{id: "research_radar-research-radar-2026-08-31",
          title: 'Research Radar — 2026-08-31',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-08-31/";
            },},{id: "research_radar-research-radar-draft-2026-09-01",
          title: 'Research Radar Draft — 2026-09-01',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-01/";
            },},{id: "research_radar-research-radar-draft-2026-09-02",
          title: 'Research Radar Draft — 2026-09-02',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-02/";
            },},{id: "research_radar-research-radar-draft-2026-09-03",
          title: 'Research Radar Draft — 2026-09-03',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-03/";
            },},{id: "research_radar-research-radar-draft-2026-09-04",
          title: 'Research Radar Draft — 2026-09-04',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-04/";
            },},{id: "research_radar-research-radar-draft-2026-09-05",
          title: 'Research Radar Draft — 2026-09-05',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-05/";
            },},{id: "research_radar-research-radar-draft-2026-09-06",
          title: 'Research Radar Draft — 2026-09-06',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-06/";
            },},{id: "research_radar-research-radar-draft-2026-09-07",
          title: 'Research Radar Draft — 2026-09-07',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-07/";
            },},{id: "research_radar-research-radar-draft-2026-09-08",
          title: 'Research Radar Draft — 2026-09-08',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-08/";
            },},{id: "research_radar-research-radar-draft-2026-09-09",
          title: 'Research Radar Draft — 2026-09-09',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-09/";
            },},{id: "research_radar-research-radar-draft-2026-09-10",
          title: 'Research Radar Draft — 2026-09-10',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-10/";
            },},{id: "research_radar-research-radar-draft-2026-09-11",
          title: 'Research Radar Draft — 2026-09-11',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-11/";
            },},{id: "research_radar-research-radar-draft-2026-09-12",
          title: 'Research Radar Draft — 2026-09-12',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-12/";
            },},{id: "research_radar-research-radar-draft-2026-09-13",
          title: 'Research Radar Draft — 2026-09-13',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-13/";
            },},{id: "research_radar-research-radar-draft-2026-09-14",
          title: 'Research Radar Draft — 2026-09-14',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-14/";
            },},{id: "research_radar-research-radar-draft-2026-09-15",
          title: 'Research Radar Draft — 2026-09-15',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-15/";
            },},{id: "research_radar-research-radar-draft-2026-09-16",
          title: 'Research Radar Draft — 2026-09-16',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-16/";
            },},{id: "research_radar-research-radar-draft-2026-09-17",
          title: 'Research Radar Draft — 2026-09-17',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-17/";
            },},{id: "research_radar-research-radar-draft-2026-09-18",
          title: 'Research Radar Draft — 2026-09-18',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-18/";
            },},{id: "research_radar-research-radar-draft-2026-09-19",
          title: 'Research Radar Draft — 2026-09-19',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-19/";
            },},{id: "research_radar-research-radar-draft-2026-09-20",
          title: 'Research Radar Draft — 2026-09-20',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-20/";
            },},{id: "research_radar-research-radar-draft-2026-09-21",
          title: 'Research Radar Draft — 2026-09-21',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-21/";
            },},{id: "research_radar-research-radar-draft-2026-09-22",
          title: 'Research Radar Draft — 2026-09-22',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-22/";
            },},{id: "research_radar-research-radar-draft-2026-09-23",
          title: 'Research Radar Draft — 2026-09-23',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-23/";
            },},{id: "research_radar-research-radar-2026-09-30",
          title: 'Research Radar — 2026-09-30',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-09-30/";
            },},{id: "research_radar-research-radar-2026-10-01",
          title: 'Research Radar — 2026-10-01',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-01/";
            },},{id: "research_radar-research-radar-2026-10-02",
          title: 'Research Radar — 2026-10-02',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-02/";
            },},{id: "research_radar-research-radar-2026-10-03",
          title: 'Research Radar — 2026-10-03',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-03/";
            },},{id: "research_radar-research-radar-2026-10-04",
          title: 'Research Radar — 2026-10-04',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-04/";
            },},{id: "research_radar-research-radar-2026-10-05",
          title: 'Research Radar — 2026-10-05',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-05/";
            },},{id: "research_radar-research-radar-2026-10-06",
          title: 'Research Radar — 2026-10-06',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-06/";
            },},{id: "research_radar-research-radar-2026-10-07",
          title: 'Research Radar — 2026-10-07',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-07/";
            },},{id: "research_radar-research-radar-2026-10-09",
          title: 'Research Radar — 2026-10-09',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-09/";
            },},{id: "research_radar-research-radar-2026-10-10",
          title: 'Research Radar — 2026-10-10',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-10/";
            },},{id: "research_radar-research-radar-2026-10-11",
          title: 'Research Radar — 2026-10-11',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-11/";
            },},{id: "research_radar-research-radar-2026-10-12",
          title: 'Research Radar — 2026-10-12',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-12/";
            },},{id: "research_radar-research-radar-2026-10-13",
          title: 'Research Radar — 2026-10-13',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-13/";
            },},{id: "research_radar-research-radar-2026-10-14",
          title: 'Research Radar — 2026-10-14',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-14/";
            },},{id: "research_radar-research-radar-2026-10-15",
          title: 'Research Radar — 2026-10-15',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-15/";
            },},{id: "research_radar-research-radar-2026-10-16",
          title: 'Research Radar — 2026-10-16',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-16/";
            },},{id: "research_radar-research-radar-2026-10-17",
          title: 'Research Radar — 2026-10-17',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-17/";
            },},{id: "research_radar-research-radar-2026-10-18",
          title: 'Research Radar — 2026-10-18',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-18/";
            },},{id: "research_radar-research-radar-2026-10-19",
          title: 'Research Radar — 2026-10-19',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-19/";
            },},{id: "research_radar-research-radar-2026-10-20",
          title: 'Research Radar — 2026-10-20',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-20/";
            },},{id: "research_radar-research-radar-2026-10-22",
          title: 'Research Radar — 2026-10-22',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-22/";
            },},{id: "research_radar-research-radar-2026-10-23",
          title: 'Research Radar — 2026-10-23',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-23/";
            },},{id: "research_radar-research-radar-2026-10-24",
          title: 'Research Radar — 2026-10-24',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-24/";
            },},{id: "research_radar-research-radar-2026-10-25",
          title: 'Research Radar — 2026-10-25',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-25/";
            },},{id: "research_radar-research-radar-2026-10-26",
          title: 'Research Radar — 2026-10-26',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-26/";
            },},{id: "research_radar-research-radar-2026-10-27",
          title: 'Research Radar — 2026-10-27',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-27/";
            },},{id: "research_radar-research-radar-2026-10-28",
          title: 'Research Radar — 2026-10-28',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-28/";
            },},{id: "research_radar-research-radar-2026-10-29",
          title: 'Research Radar — 2026-10-29',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-29/";
            },},{id: "research_radar-research-radar-2026-10-30",
          title: 'Research Radar — 2026-10-30',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-30/";
            },},{id: "research_radar-research-radar-2026-10-31",
          title: 'Research Radar — 2026-10-31',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-10-31/";
            },},{id: "research_radar-research-radar-2026-11-01",
          title: 'Research Radar — 2026-11-01',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-01/";
            },},{id: "research_radar-research-radar-2026-11-02",
          title: 'Research Radar — 2026-11-02',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-02/";
            },},{id: "research_radar-research-radar-2026-11-03",
          title: 'Research Radar — 2026-11-03',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-03/";
            },},{id: "research_radar-research-radar-2026-11-04",
          title: 'Research Radar — 2026-11-04',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-04/";
            },},{id: "research_radar-research-radar-2026-11-05",
          title: 'Research Radar — 2026-11-05',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-05/";
            },},{id: "research_radar-research-radar-2026-11-06",
          title: 'Research Radar — 2026-11-06',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-06/";
            },},{id: "research_radar-research-radar-2026-11-07",
          title: 'Research Radar — 2026-11-07',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-07/";
            },},{id: "research_radar-research-radar-2026-11-08",
          title: 'Research Radar — 2026-11-08',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-08/";
            },},{id: "research_radar-research-radar-2026-11-09",
          title: 'Research Radar — 2026-11-09',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-09/";
            },},{id: "research_radar-research-radar-2026-11-10",
          title: 'Research Radar — 2026-11-10',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-10/";
            },},{id: "research_radar-research-radar-2026-11-11",
          title: 'Research Radar — 2026-11-11',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-11/";
            },},{id: "research_radar-research-radar-2026-11-12",
          title: 'Research Radar — 2026-11-12',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-12/";
            },},{id: "research_radar-research-radar-2026-11-13",
          title: 'Research Radar — 2026-11-13',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-13/";
            },},{id: "research_radar-research-radar-2026-11-14",
          title: 'Research Radar — 2026-11-14',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-14/";
            },},{id: "research_radar-research-radar-2026-11-15",
          title: 'Research Radar — 2026-11-15',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-15/";
            },},{id: "research_radar-research-radar-2026-11-16",
          title: 'Research Radar — 2026-11-16',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-16/";
            },},{id: "research_radar-research-radar-2026-11-17",
          title: 'Research Radar — 2026-11-17',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-17/";
            },},{id: "research_radar-research-radar-2026-11-18",
          title: 'Research Radar — 2026-11-18',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-18/";
            },},{id: "research_radar-research-radar-2026-11-19",
          title: 'Research Radar — 2026-11-19',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-19/";
            },},{id: "research_radar-research-radar-2026-11-20",
          title: 'Research Radar — 2026-11-20',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-20/";
            },},{id: "research_radar-research-radar-2026-11-21",
          title: 'Research Radar — 2026-11-21',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-21/";
            },},{id: "research_radar-research-radar-2026-11-22",
          title: 'Research Radar — 2026-11-22',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-22/";
            },},{id: "research_radar-research-radar-2026-11-23",
          title: 'Research Radar — 2026-11-23',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-23/";
            },},{id: "research_radar-research-radar-2026-11-25",
          title: 'Research Radar — 2026-11-25',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-25/";
            },},{id: "research_radar-research-radar-2026-11-26",
          title: 'Research Radar — 2026-11-26',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-26/";
            },},{id: "research_radar-research-radar-2026-11-27",
          title: 'Research Radar — 2026-11-27',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-11-27/";
            },},{id: "research_radar-research-radar-2026-12-01",
          title: 'Research Radar — 2026-12-01',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-12-01/";
            },},{id: "research_radar-research-radar-2026-12-25",
          title: 'Research Radar — 2026-12-25',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-12-25/";
            },},{id: "research_radar-research-radar-2026-12-26",
          title: 'Research Radar — 2026-12-26',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-12-26/";
            },},{id: "research_radar-research-radar-2026-12-27",
          title: 'Research Radar — 2026-12-27',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-12-27/";
            },},{id: "research_radar-research-radar-2026-12-28",
          title: 'Research Radar — 2026-12-28',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-12-28/";
            },},{id: "research_radar-research-radar-2026-12-29",
          title: 'Research Radar — 2026-12-29',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-12-29/";
            },},{id: "research_radar-research-radar-2026-12-30",
          title: 'Research Radar — 2026-12-30',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-12-30/";
            },},{id: "research_radar-research-radar-2026-12-31",
          title: 'Research Radar — 2026-12-31',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2026-12-31/";
            },},{id: "research_radar-research-radar-2027-01-01",
          title: 'Research Radar — 2027-01-01',
          description: "",
          section: "Research_radar",handler: () => {
              window.location.href = "/research-radar/2027-01-01/";
            },},{
        id: 'social-email',
        title: 'email',
        section: 'Socials',
        handler: () => {
          window.open("mailto:%79%69%72%75_%63%68%65%6E@%75.%64%75%6B%65.%6E%75%73.%65%64%75", "_blank");
        },
      },{
        id: 'social-github',
        title: 'GitHub',
        section: 'Socials',
        handler: () => {
          window.open("https://github.com/CHENyiru3", "_blank");
        },
      },{
        id: 'social-linkedin',
        title: 'LinkedIn',
        section: 'Socials',
        handler: () => {
          window.open("https://www.linkedin.com/in/yiru-chen-a558163b4", "_blank");
        },
      },{
        id: 'social-orcid',
        title: 'ORCID',
        section: 'Socials',
        handler: () => {
          window.open("https://orcid.org/0009-0002-5114-4947", "_blank");
        },
      },{
        id: 'social-rss',
        title: 'RSS Feed',
        section: 'Socials',
        handler: () => {
          window.open("/feed.xml", "_blank");
        },
      },{
        id: 'social-scholar',
        title: 'Google Scholar',
        section: 'Socials',
        handler: () => {
          window.open("https://scholar.google.com/citations?user=Rfv54HwAAAAJ", "_blank");
        },
      },{
      id: 'light-theme',
      title: 'Change theme to light',
      description: 'Change the theme of the site to Light',
      section: 'Theme',
      handler: () => {
        setThemeSetting("light");
      },
    },
    {
      id: 'dark-theme',
      title: 'Change theme to dark',
      description: 'Change the theme of the site to Dark',
      section: 'Theme',
      handler: () => {
        setThemeSetting("dark");
      },
    },
    {
      id: 'system-theme',
      title: 'Use system default theme',
      description: 'Change the theme of the site to System Default',
      section: 'Theme',
      handler: () => {
        setThemeSetting("system");
      },
    },];

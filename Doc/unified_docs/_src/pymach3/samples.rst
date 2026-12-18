Sample Handler
==============

This module deals with sampling from the posterior density function of your 
particular experimental model at different points, given your data. 
        
In order to do this, you will generally need to create a SampleHandler object derived from :py:class:`pyMaCh3._pyMaCh3.samples.SampleHandlerBase`
for each sample of events for your experiment. For some more details, see :doc:`Implementing Samples and Parameters </api-groups/samples-and-parameters>`.
The code examples there are written using c++ however the general ideas are the same. 
Happy sampling!

.. automodapi:: pyMaCh3._pyMaCh3.samples
